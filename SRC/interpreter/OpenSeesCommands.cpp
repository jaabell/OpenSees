/* *****************************************************************************
Copyright (c) 2015-2017, The Regents of the University of California (Regents).
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

The views and conclusions contained in the software and documentation are those
of the authors and should not be interpreted as representing official policies,
either expressed or implied, of the FreeBSD Project.

REGENTS SPECIFICALLY DISCLAIMS ANY WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE.
THE SOFTWARE AND ACCOMPANYING DOCUMENTATION, IF ANY, PROVIDED HEREUNDER IS
PROVIDED "AS IS". REGENTS HAS NO OBLIGATION TO PROVIDE MAINTENANCE, SUPPORT,
UPDATES, ENHANCEMENTS, OR MODIFICATIONS.

*************************************************************************** */


// Written: Minjie

// Description: all opensees APIs are defined or declared here
//

#include "OpenSeesCommands.h"
#include <OPS_Globals.h>
#include <elementAPI.h>
#include <profiler/Profiler.h>           // Ladruno stack profiler (P5 command)
#include <profiler/ProfilerHDF5Writer.h>
#include <profiler/ProfilerRunMeta.h>    // Ladruno ADR-75 P1i: nElem/nNode/threads
#include <cstdio>                        // Ladruno (ADR-74): checkpoint tmp-file remove/rename
#include <string>
#include <UniaxialMaterial.h>
#include <NDMaterial.h>
#include <SectionForceDeformation.h>
#include <SectionRepres.h>
#include <TimeSeries.h>
#include <CrdTransf.h>
#include <Damping.h>
#include <BeamIntegration.h>
#include <NodalLoad.h>
#include <AnalysisModel.h>
#include <PlainHandler.h>
#include <RCM.h>
#include <AMDNumberer.h>
#include <LimitCurve.h>
#include <DamageModel.h>
#include <FrictionModel.h>
#include <HystereticBackbone.h>
#include <StiffnessDegradation.h>
#include <StrengthDegradation.h>
#include <UnloadingRule.h>
#include <YieldSurface_BC.h>
#include <CyclicModel.h>
#include <FileStream.h>
#include <CTestNormUnbalance.h>
#include <NewtonRaphson.h>
#include <TransformationConstraintHandler.h>
#include <Newmark.h>
#include <GimmeMCK.h>
#include <HarmonicSteadyState.h>
#include <ProfileSPDLinSolver.h>
#include <ProfileSPDLinDirectSolver.h>
#include <ProfileSPDLinSOE.h>
#include <SymBandEigenSolver.h>
#include <SymBandEigenSOE.h>
#include <FullGenEigenSolver.h>
#include <FullGenEigenSOE.h>
#include <LadrunoComplexEigen.h>   // Ladruno ADR46
#include <vector>                  // Ladruno ADR46
#include <SymmGeneralizedEigenSolver.h>
#include <SymmGeneralizedEigenSOE.h>
#include <ArpackSOE.h>
#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
#include <LadrunoCMSOptions.h>
#include <LadrunoCMSEigenSOE.h>
#include <LadrunoCMSEigenSolver.h>
#include <mpi.h>
#endif
// Ladruno ADR43: FEAST band-targeted eigensolver
#include <FeastEigenSOE.h>
#include <FeastEigenSolver.h>
#include <LoadControl.h>
#include <CTestPFEM.h>
#include <PFEMIntegrator.h>
#include <TransientIntegrator.h>      // Ladruno: profiler dt_cr (getCriticalTimeStep)
#include <Element.h>                  // Ladruno: ADR-52 W1-I1b trial-state element update()
#include <ElementIter.h>             // Ladruno: ADR-52 W1-I1b trial-state element update()
#include <LadrunoArcLength.h>         // Ladruno: Layer-B reduceStep/revert runtime command
#include <LadrunoLoadControl.h>       // Ladruno (ADR-80 S1): -extrapolate predictor
#include <LadrunoDynamicRelaxation.h> // Ladruno: rung-5 DR settling/micro-burst query command
#include <LadrunoSolverQuery.h>       // Ladruno (#729): shared ladrunoArcLength/ladrunoDR dispatch
#include <LadrunoSymmetryGuardQuery.h>   // Ladruno WP-221: shared ladrunoSymmetryGuard
#include <LadrunoActivation.h>          // Ladruno WP-296: shared ladrunoActivate
#include <LadrunoStaggeredDriver.h>   // Ladruno (ADR-73 P2): iterated fixed-stress overlay driver
#include <classTags.h>               // Ladruno: INTEGRATOR_TAGS_LadrunoArcLength guard
#include <PFEMSolver.h>
#include <PFEMLinSOE.h>
#include <SparsePythonFactory.h>
#include <SparsePythonEigenFactory.h>
#include <Accelerator.h>
#include <KrylovAccelerator.h>
#include <AcceleratedNewton.h>
#include <LadrunoFactorReuse.h>   // Ladruno WP-188
#include <RaphsonAccelerator.h>
#include <SecantAccelerator1.h>
#include <SecantAccelerator2.h>
#include <SecantAccelerator3.h>
#include <PeriodicAccelerator.h>
#include <LineSearch.h>
#include <InitialInterpolatedLineSearch.h>
#include <BisectionLineSearch.h>
#include <SecantLineSearch.h>
#include <RegulaFalsiLineSearch.h>
#include <NewtonLineSearch.h>
#include <FileDatastore.h>
#include <Mesh.h>
#ifdef _MUMPS
#include <MumpsSolver.h>
#include <MumpsSOE.h>
#endif
// Ladruno ADR-75 P1b: MKL PARDISO — the DESKTOP (shared-memory) sparse-direct
// solver. Complements, does not replace, MUMPS (which owns the MPI/cluster
// lane). Only compiled when the build found MKL.
#ifdef _PARDISO
#include <PARDISOGenLinSOE.h>
#include <PARDISOGenLinSolver.h>
#endif
#include <BackgroundMesh.h>

#ifdef _ITPACK
#include <ItpackLinSOE.h>
#include <ItpackLinSolver.h>
#endif

#ifdef _PARALLEL_INTERPRETERS
bool setMPIDSOEFlag = false;

#include <mpi.h>
#include <MPI_MachineBroker.h>
#include <ParallelNumberer.h>
#include <LadrunoParallelNumberer.h>   // Ladruno (ADR-74)
#include <DistributedDisplacementControl.h>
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
#ifdef _MUMPS
#include <MumpsParallelSOE.h>
#include <MumpsParallelSolver.h>
#include <MPI_Channel.h>   // Ladruno ADR43 P3a: -commSplit sub-comm channel wiring
#endif
#elif _PARALLEL_PROCESSING
#include <mpi.h>
#include <PartitionedDomain.h>
#ifdef _MUMPS
#include <MumpsParallelSOE.h>
#include <MumpsParallelSolver.h>
#endif
#endif


// active object
static OpenSeesCommands* cmds = 0;

OpenSeesCommands::OpenSeesCommands(DL_Interpreter* interp)
    :interpreter(interp), theDomain(0), 
     ndf(0), ndm(0),
     theSOE(0), theEigenSOE(0), theNumberer(0), theHandler(0),
     theStaticIntegrator(0), theTransientIntegrator(0),
     theAlgorithm(0), theStaticAnalysis(0), theTransientAnalysis(0),
     theVariableTimeStepTransientAnalysis(0),
     thePFEMAnalysis(0),
     theAnalysisModel(0), theTest(0), numEigen(0), theDatabase(0),
     theBroker(), theTimer(), theSimulationInfo(), theMachineBroker(0),
     theChannels(0), numChannels(0), reliability(0)
{
#ifdef _PARALLEL_INTERPRETERS
    theMachineBroker = new MPI_MachineBroker(&theBroker, 0, 0);
    int rank = theMachineBroker->getPID();
    int np = theMachineBroker->getNP();
    if (rank == 0) {
        theChannels = new Channel *[np-1];
        numChannels = np-1;

        for (int j=0; j<np-1; j++) {
            Channel *otherChannel = theMachineBroker->getRemoteProcess();
            theChannels[j] = otherChannel;
        }
    } else {
        theChannels = new Channel *[1];
        numChannels = 1;
        theChannels[0] = theMachineBroker->getMyChannel();
    }
#endif

    cmds = this;

    theDomain = new Domain;

    reliability = new OpenSeesReliabilityCommands(theDomain);
}

OpenSeesCommands::~OpenSeesCommands()
{
    if (reliability != 0) delete reliability;
    if (theDomain != 0) delete theDomain;
    if (theDatabase != 0) delete theDatabase;
    cmds = 0;

#ifdef _PARALLEL_INTERPRETERS
    if (theChannels != 0) {
        delete [] theChannels;
    }
    if (theMachineBroker != 0) {
        // called in cleanup function, opserr not working
	std::cerr << "Process "<<theMachineBroker->getPID() << " Terminating\n";
	theMachineBroker->shutdown();
	delete theMachineBroker;
    }
#endif

}

DL_Interpreter*
OpenSeesCommands::getInterpreter()
{
    return interpreter;
}

Domain*
OpenSeesCommands::getDomain()
{
    return theDomain;
}

ReliabilityDomain*
OpenSeesCommands::getReliabilityDomain()
{
  if (reliability == 0) {
    return 0;
  }
  return reliability->getDomain();
}

AnalysisModel** OpenSeesCommands::getAnalysisModel()
{
    return &theAnalysisModel;
}

void
OpenSeesCommands::setSOE(LinearSOE* soe)
{
    // if not in analysis object, delete old one
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theSOE != 0) {
	    delete theSOE;
	    theSOE = 0;
	}
    }

    // set new one
    theSOE = soe;
    if (soe == 0) return;

    // set in analysis object
    if (theStaticAnalysis != 0) {
	theStaticAnalysis->setLinearSOE(*soe);
    }
    if (theTransientAnalysis != 0) {
	theTransientAnalysis->setLinearSOE(*soe);
    }
}

int
OpenSeesCommands::eigen(int typeSolver, double shift,
			bool generalizedAlgo, bool findSmallest,
            EigenSOE *providedEigenSOE)
{
    //
    // create a transient analysis if no analysis exists
    //
    bool newanalysis = false;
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
        setIntegrator(new Newmark(0.5,0.25), true);
	}
	if (theSOE == 0) {
	    ProfileSPDLinSolver *theSolver;
	    theSolver = new ProfileSPDLinDirectSolver();
	    theSOE = new ProfileSPDLinSOE(*theSolver);
	}

	theTransientAnalysis = new DirectIntegrationAnalysis(*theDomain,
							     *theHandler,
							     *theNumberer,
							     *theAnalysisModel,
							     *theAlgorithm,
							     *theSOE,
							     *theTransientIntegrator,
							     theTest);
	newanalysis = true;
    }

    //
    // create or assign an eigen system and solver
    //
    bool eigenSOEUpdated = false;

    if (providedEigenSOE != 0) {
        theEigenSOE = providedEigenSOE;
        eigenSOEUpdated = true;
    } else {
        if (theEigenSOE != 0) {
            if (theEigenSOE->getClassTag() != typeSolver) {
                //	delete theEigenSOE;
                theEigenSOE = 0;
            }
        }

        if (theEigenSOE == 0) {

            if (typeSolver == EigenSOE_TAGS_SymBandEigenSOE) {
                SymBandEigenSolver *theEigenSolver = new SymBandEigenSolver();
                theEigenSOE = new SymBandEigenSOE(*theEigenSolver, *theAnalysisModel);

            } else if (typeSolver == EigenSOE_TAGS_FullGenEigenSOE) {

                FullGenEigenSolver *theEigenSolver = new FullGenEigenSolver();
                theEigenSOE = new FullGenEigenSOE(*theEigenSolver, *theAnalysisModel);

            } else if (typeSolver == EigenSOE_TAGS_SymmGeneralizedEigenSOE) {

#ifdef _WIN32
                opserr << "SymmGeneralizedEigenSolver not currently compiled for Windows" << endln;
#else
                SymmGeneralizedEigenSolver *theEigenSolver = new SymmGeneralizedEigenSolver();
                theEigenSOE = new SymmGeneralizedEigenSOE(*theEigenSolver, *theAnalysisModel);
#endif

            } else {

                theEigenSOE = new ArpackSOE(shift);

            }

            eigenSOEUpdated = true;
        }
    }

    //
    // set the eigen soe in the system if reassigned/created
    //
    // Ladruno: also (re)attach when the analysis is the ephemeral one built
    // above. The ephemeral DirectIntegrationAnalysis is deleted after every
    // eigen call (its destructor frees nothing, so the cached theEigenSOE
    // survives), and the NEXT no-analysis call builds a fresh analysis whose
    // internal EigenSOE is null. With a same-type cached SOE eigenSOEUpdated
    // stays false and upstream never re-attaches -> "no EigenSOE has been
    // set" on every second consecutive eigen. Classic Tcl re-attaches, so it
    // never had the bug; upstream openseespy does (upstream candidate).
    if ((eigenSOEUpdated || newanalysis) && theEigenSOE != 0) {
        if (theStaticAnalysis != 0) {
            theStaticAnalysis->setEigenSOE(*theEigenSOE);
        } else if (theTransientAnalysis != 0) {
            theTransientAnalysis->setEigenSOE(*theEigenSOE);
        }
    }


    // run analysis
    int result = 0;
    if (theStaticAnalysis != 0) {
	result = theStaticAnalysis->eigen(numEigen, generalizedAlgo, findSmallest);
    } else if (theTransientAnalysis != 0) {
	result = theTransientAnalysis->eigen(numEigen, generalizedAlgo, findSmallest);
    }
    if (newanalysis) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
    }

    // Ladruno ADR43: FEAST — the BAND defines how many modes exist, but the
    // analysis loop above ran with a requested cap. Reconcile: trim the
    // domain's eigenvalue list to the found count so scripts and
    // modalProperties see exactly the modes in the band (entries beyond the
    // found count are silent zeros from the solver, never real modes).
    if (result == 0 && theEigenSOE != 0 &&
	theEigenSOE->getClassTag() == EigenSOE_TAGS_FeastEigenSOE) {
	FeastEigenSOE *fsoe = static_cast<FeastEigenSOE *>(theEigenSOE);
	const int mFound = fsoe->getNumFoundModes();
	if (mFound < numEigen) {
	    // WP-203: trims the node eigenvectors too (modalProperties abort)
	    FeastEigenSOE::trimDomainModes(*theDomain, mFound);
	    numEigen = mFound;
	}
    }

    if (result == 0) {
	const Vector &eigenvalues = theDomain->getEigenvalues();
	double* data = new double[numEigen];
	for (int i=0; i<numEigen; i++) {
	    data[i] = eigenvalues(i);
	}
	OPS_SetDoubleOutput(&numEigen, data, false);
	delete [] data;
    }

    return result;
}

int* OPS_GetNumEigen()                                                          
{                                                                               
    static int numEigen = 0;                                                    
    if (cmds == 0) return 0;                                                    
    numEigen = cmds->getNumEigen();                                             
    int numdata = 1;                                                            
    if (OPS_SetIntOutput(&numdata, &numEigen, true) < 0) {
        opserr << "WARNING failed to set output\n";                             
        return 0;                                                               
    }                                                                           
                                                                                
    return &numEigen;                                                           
}

void
OpenSeesCommands::setNumberer(DOF_Numberer* numberer)
{
    // if not in analysis object, delete old one
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theNumberer != 0) {
	    delete theNumberer;
	    theNumberer = 0;
	}
    }

    // set new one
    theNumberer = numberer;
    if (numberer == 0) return;

    // set in analysis object
    if (theStaticAnalysis != 0) {
	theStaticAnalysis->setNumberer(*numberer);
    }
    if (theTransientAnalysis != 0) {
	theTransientAnalysis->setNumberer(*numberer);
    }
}

void
OpenSeesCommands::setHandler(ConstraintHandler* handler)
{
    // if not in analysis object, delete old one and set new one
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theHandler != 0) {
	    delete theHandler;
	    theHandler = 0;
	}
	theHandler = handler;
	return;
    }

    // if analysis object is created, not set new one
    if (handler != 0) {
	opserr<<"WARNING can't set handler after analysis is created\n";
	delete handler;
    }

}

void
OpenSeesCommands::setCTest(ConvergenceTest* test)
{
    // if not in analysis object, delete old one and set new one
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theTest != 0) {
	    delete theTest;
	    theTest = 0;
	}
	theTest = test;
	return;
    }

    // set new one
    theTest = test;
    if (test == 0) return;

    // set in analysis object
    if (theStaticAnalysis != 0) {
	theStaticAnalysis->setConvergenceTest(*test);
    }
    if (theTransientAnalysis != 0) {
	theTransientAnalysis->setConvergenceTest(*test);
    }
}

void
OpenSeesCommands::setStaticIntegrator(StaticIntegrator* integrator)
{
    // error in transient analysis
    if (theTransientAnalysis != 0) {
	opserr<<"WARNING can't set static integrator in transient analysis\n";
	if (integrator != 0) {
	    delete integrator;
	}
	return;
    }

    // if not in static analysis object, delete old one
    if (theStaticAnalysis==0) {
	if (theStaticIntegrator != 0) {
	    delete theStaticIntegrator;
	    theStaticIntegrator = 0;
	}
    }

    // set new one
    setIntegrator(integrator, false);
    if (integrator == 0) return;

    // set in analysis object
    if (theStaticAnalysis != 0) {
	theStaticAnalysis->setIntegrator(*integrator);
    }
}

void
OpenSeesCommands::setTransientIntegrator(TransientIntegrator* integrator)
{
    // error in static analysis
    if (theStaticAnalysis != 0) {
	opserr<<"WARNING can't set transient integrator in static analysis\n";
	if (integrator != 0) {
	    delete integrator;
	}
	return;
    }

    // if not in transient analysis object, delete old one
    if (theTransientAnalysis==0) {
	if (theTransientIntegrator != 0) {
	    delete theTransientIntegrator;
	    theTransientIntegrator = 0;
	}
    }

    // set new one
    setIntegrator(integrator, true);
    if (integrator == 0) return;

    // set in analysis object
    if (theTransientAnalysis != 0) {
	theTransientAnalysis->setIntegrator(*integrator);
    }
}

void OpenSeesCommands::setIntegrator(Integrator* inte,
                                     bool transient) {
  if (inte == 0) {
    return;
  }
  if (transient) {
    theTransientIntegrator = (TransientIntegrator*)inte;
  } else {
    theStaticIntegrator = (StaticIntegrator*)inte;
  }
  if (this->reliability != 0) {
    this->reliability->setSensitivityAlgorithm(inte);
  }
}

void
OpenSeesCommands::setAlgorithm(EquiSolnAlgo* algorithm)
{
    // if not in analysis object, delete old one
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theAlgorithm != 0) {
	    delete theAlgorithm;
	    theAlgorithm = 0;
	}
    }

    // set new one
    theAlgorithm = algorithm;
    if (algorithm == 0) return;

    // set in analysis object
    if (theStaticAnalysis != 0) {
	theStaticAnalysis->setAlgorithm(*algorithm);
	if (theTest != 0) {
	    algorithm->setConvergenceTest(theTest);
	}
    }
    if (theTransientAnalysis != 0) {
	theTransientAnalysis->setAlgorithm(*algorithm);
	if (theTest != 0) {
	    algorithm->setConvergenceTest(theTest);
	}
    }
}

void
OpenSeesCommands::setStaticAnalysis(bool suppress)
{
    // delete the old analysis
    if (theStaticAnalysis != 0) {
	delete theStaticAnalysis;
	theStaticAnalysis = 0;
    }
    if (theTransientAnalysis != 0) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
    }

    // create static analysis
    if (theAnalysisModel == 0) {
	theAnalysisModel = new AnalysisModel();
    }
    if (theTest == 0) {
	theTest = new CTestNormUnbalance(1.0e-6,25,0);
    }
    if (theAlgorithm == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Static - no Algorithm yet specified, \n";
	opserr << " NewtonRaphson default will be used\n";
      }
	theAlgorithm = new NewtonRaphson(*theTest);
    }
    if (theHandler == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Static - no ConstraintHandler yet specified, \n";
	opserr << " PlainHandler default will be used\n";
      }
	theHandler = new PlainHandler();
    }
    if (theNumberer == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Static - no Numberer specified, \n";
	opserr << " RCM default will be used\n";
      }
	RCM* theRCM = new RCM(false);
	theNumberer = new DOF_Numberer(*theRCM);
    }
    if (theStaticIntegrator == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Static - no Integrator specified, \n";
	opserr << " StaticIntegrator default will be used\n";
      }
    setIntegrator(new LoadControl(1, 1, 1, 1), false);
    }
    if (theSOE == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Static - no LinearSOE specified, \n";
	opserr << " ProfileSPDLinSOE default will be used\n";
      }
	ProfileSPDLinSolver *theSolver;
	theSolver = new ProfileSPDLinDirectSolver();
	theSOE = new ProfileSPDLinSOE(*theSolver);
    }

    theStaticAnalysis = new StaticAnalysis(*theDomain,
    					   *theHandler,
    					   *theNumberer,
    					   *theAnalysisModel,
    					   *theAlgorithm,
    					   *theSOE,
    					   *theStaticIntegrator,
    					   theTest);

    if (theEigenSOE != 0) {
	theStaticAnalysis->setEigenSOE(*theEigenSOE);
    }

#ifdef _PARALLEL_INTERPRETERS
    if (setMPIDSOEFlag) {
        ((MPIDiagonalSOE*)theSOE)->setAnalysisModel(*theAnalysisModel);
    }
#endif
}

int
OpenSeesCommands::setPFEMAnalysis(bool suppress)
{
    // delete the old analysis
    if (theStaticAnalysis != 0) {
	delete theStaticAnalysis;
	theStaticAnalysis = 0;
    }
    if (theTransientAnalysis != 0) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
    }

    // create PFEM analysis
    if(OPS_GetNumRemainingInputArgs() < 3) {
	opserr<<"WARNING: wrong no of args -- analysis PFEM dtmax dtmin gravity <ratio>\n";
	return -1;
    }

    int numdata = 1;
    double dtmax, dtmin, gravity, ratio=0.5;
    if (OPS_GetDoubleInput(&numdata, &dtmax) < 0) {
	opserr<<"WARNING: invalid dtmax \n";
	return -1;
    }
    if (OPS_GetDoubleInput(&numdata, &dtmin) < 0) {
	opserr<<"WARNING: invalid dtmin \n";
	return -1;
    }
    if (OPS_GetDoubleInput(&numdata, &gravity) < 0) {
	opserr<<"WARNING: invalid gravity \n";
	return -1;
    }
    if(OPS_GetNumRemainingInputArgs() > 0) {
	if (OPS_GetDoubleInput(&numdata, &ratio) < 0) {
	    opserr<<"WARNING: invalid ratio \n";
	    return -1;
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
        setIntegrator(new PFEMIntegrator(), true);
    }
    if(theSOE == 0) {
	PFEMSolver* theSolver = new PFEMSolver();
	theSOE = new PFEMLinSOE(*theSolver);
    }
    thePFEMAnalysis = new PFEMAnalysis(*theDomain,
				       *theHandler,
				       *theNumberer,
				       *theAnalysisModel,
				       *theAlgorithm,
				       *theSOE,
				       *theTransientIntegrator,
				       theTest,dtmax,dtmin,gravity,ratio);

    theTransientAnalysis = thePFEMAnalysis;

    if (theEigenSOE != 0) {
	theTransientAnalysis->setEigenSOE(*theEigenSOE);
    }

#ifdef _PARALLEL_INTERPRETERS
    if (setMPIDSOEFlag) {
        ((MPIDiagonalSOE*)theSOE)->setAnalysisModel(*theAnalysisModel);
    }
#endif

    return 0;
}

void
OpenSeesCommands::setVariableAnalysis(bool suppress)
{
    // delete the old analysis
    if (theStaticAnalysis != 0) {
	delete theStaticAnalysis;
	theStaticAnalysis = 0;
    }
    if (theTransientAnalysis != 0) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
    }

    // make sure all the components have been built,
    // otherwise print a warning and use some defaults
    if (theAnalysisModel == 0) {
	theAnalysisModel = new AnalysisModel();
    }

    if (theTest == 0) {
	theTest = new CTestNormUnbalance(1.0e-6,25,0);
    }

    if (theAlgorithm == 0) {
      if (!suppress) {
	opserr << "WARNING analysis VariableTransient - no Algorithm yet specified, \n";
	opserr << " NewtonRaphson default will be used\n";
      }
	theAlgorithm = new NewtonRaphson(*theTest);
    }

    if (theHandler == 0) {
      if (!suppress) {
	opserr << "WARNING analysis VariableTransient dt tFinal - no ConstraintHandler\n";
	opserr << " yet specified, PlainHandler default will be used\n";
      }
	theHandler = new PlainHandler();
    }

    if (theNumberer == 0) {
      if (!suppress) {
	opserr << "WARNING analysis VariableTransient dt tFinal - no Numberer specified, \n";
	opserr << " RCM default will be used\n";
      }
	RCM *theRCM = new RCM(false);
	theNumberer = new DOF_Numberer(*theRCM);
    }

    if (theTransientIntegrator == 0) {
      if (!suppress) {
	opserr << "WARNING analysis VariableTransient dt tFinal - no Integrator specified, \n";
	opserr << " Newmark(.5,.25) default will be used\n";
      }
        setIntegrator(new Newmark(0.5, 0.25), true);
    }

    if (theSOE == 0) {
      if (!suppress) {
	opserr << "WARNING analysis VariableTransient dt tFinal - no LinearSOE specified, \n";
	opserr << " ProfileSPDLinSOE default will be used\n";
      }
	ProfileSPDLinSolver *theSolver;
	theSolver = new ProfileSPDLinDirectSolver();
	theSOE = new ProfileSPDLinSOE(*theSolver);
    }

    theVariableTimeStepTransientAnalysis = new VariableTimeStepDirectIntegrationAnalysis
	(*theDomain,
	 *theHandler,
	 *theNumberer,
	 *theAnalysisModel,
	 *theAlgorithm,
	 *theSOE,
	 *theTransientIntegrator,
	 theTest);

    // set the pointer for variable time step analysis
    theTransientAnalysis = theVariableTimeStepTransientAnalysis;

    if (theEigenSOE != 0) {
	theTransientAnalysis->setEigenSOE(*theEigenSOE);
    }

}

void
OpenSeesCommands::setTransientAnalysis(bool suppress)
{
    // delete the old analysis
    if (theStaticAnalysis != 0) {
	delete theStaticAnalysis;
	theStaticAnalysis = 0;
    }
    if (theTransientAnalysis != 0) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
    }

    // create transient analysis
    if (theAnalysisModel == 0) {
	theAnalysisModel = new AnalysisModel();
    }
    if (theTest == 0) {
	theTest = new CTestNormUnbalance(1.0e-6,25,0);
    }
    if (theAlgorithm == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Transient - no Algorithm yet specified, \n";
	opserr << " NewtonRaphson default will be used\n";
      }
	theAlgorithm = new NewtonRaphson(*theTest);
    }
    if (theHandler == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Transient - no ConstraintHandler yet specified, \n";
	opserr << " PlainHandler default will be used\n";
      }
	theHandler = new PlainHandler();
    }
    if (theNumberer == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Transient - no Numberer specified, \n";
	opserr << " RCM default will be used\n";
      }
	RCM* theRCM = new RCM(false);
	theNumberer = new DOF_Numberer(*theRCM);
    }
    if (theTransientIntegrator == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Transient - no Integrator specified, \n";
	opserr << " TransientIntegrator default will be used\n";
      }
    setIntegrator(new Newmark(0.5,0.25), true);
    }
    if (theSOE == 0) {
      if (!suppress) {
	opserr << "WARNING analysis Transient - no LinearSOE specified, \n";
	opserr << " ProfileSPDLinSOE default will be used\n";
      }
	ProfileSPDLinSolver *theSolver;
	theSolver = new ProfileSPDLinDirectSolver();
	theSOE = new ProfileSPDLinSOE(*theSolver);
    }

    // Get the number of sub-levels and sub-steps
    OPS_ResetCurrentInputArg(2);
    int numSubLevels = 0;
    int numSubSteps = 10;
    int numData = 1;
    while (OPS_GetNumRemainingInputArgs() >= 2) {
        const char* opt = OPS_GetString();
        if (strcmp(opt, "-numSubLevels") == 0 || strcmp(opt, "numSubLevels") == 0) {
            if (OPS_GetIntInput(&numData, &numSubLevels) < 0) {
                opserr << "WARNING analysis Transient - failed to read -numSubLevels <numSubLevels>\n";
                return;
            }
        } else if (strcmp(opt, "-numSubSteps") == 0 || strcmp(opt, "numSubSteps") == 0) {
            if (OPS_GetIntInput(&numData, &numSubSteps) < 0) {
                opserr << "WARNING analysis Transient - failed to read -numSubSteps <numSubSteps>\n";
                return;
            }
        }
    }

    theTransientAnalysis = new DirectIntegrationAnalysis(*theDomain,
							 *theHandler,
							 *theNumberer,
							 *theAnalysisModel,
							 *theAlgorithm,
							 *theSOE,
							 *theTransientIntegrator,
							 theTest, numSubLevels, numSubSteps);
    if (theEigenSOE != 0) {
	theTransientAnalysis->setEigenSOE(*theEigenSOE);
    }
#ifdef _PARALLEL_INTERPRETERS
	if (setMPIDSOEFlag) {
	  ((MPIDiagonalSOE*) theSOE)->setAnalysisModel(*theAnalysisModel);
	}
#endif
}

void
OpenSeesCommands::wipeAnalysis()
{
    if (theStaticAnalysis==0 && theTransientAnalysis==0) {
	if (theSOE != 0) delete theSOE;
	if (theEigenSOE != 0) delete theEigenSOE;
	if (theNumberer != 0) delete theNumberer;
	if (theHandler != 0) delete theHandler;
	if (theStaticIntegrator != 0) delete theStaticIntegrator;
	if (theTransientIntegrator != 0) delete theTransientIntegrator;
	if (theAlgorithm != 0) delete theAlgorithm;
	if (theTest != 0) delete theTest;
    }

    if (theStaticAnalysis != 0) {
    	theStaticAnalysis->clearAll();
    	delete theStaticAnalysis;
    }
    if (theTransientAnalysis != 0) {
    	theTransientAnalysis->clearAll();
    	delete theTransientAnalysis;
    }

    theAlgorithm = 0;
    theHandler = 0;
    theNumberer = 0;
    theAnalysisModel = 0;
    theSOE = 0;
    theEigenSOE = 0;
    theStaticIntegrator = 0;
    theTransientIntegrator = 0;
    theStaticAnalysis = 0;
    theTransientAnalysis = 0;
    theVariableTimeStepTransientAnalysis = 0;
    thePFEMAnalysis = 0;
    theTest = 0;

    // Ladruno (WP-101 r2): an ADR-41 held-load augmentation sweep is analysis-scoped, and
    // while its flag is ON Domain::commit() is recorder-silent. A deck that forgets
    // ladrunoEndAugment and then rebuilds its analysis would otherwise carry the silence into
    // the new one and lose every later recorder sample. Domain::clearAll() covers `wipe`;
    // this covers `wipeAnalysis`.
    if (theDomain != 0)
        theDomain->setContactAugmenting(false);
}

void
OpenSeesCommands::wipe()
{
    this->wipeAnalysis();

    // data base
    if (theDatabase != 0) {
	delete theDatabase;
	theDatabase = 0;
    }

    // wipe domain
    if (theDomain != 0) {
	theDomain->clearAll();
    }

    // wipe all meshes
    OPS_clearAllMesh();
    OPS_getBgMesh().clearAll();

    // time set to zero
    ops_Dt = 0.0;

    // wipe uniaxial material
    OPS_clearAllUniaxialMaterial();
    OPS_clearAllNDMaterial();

    // wipe sections
    OPS_clearAllSectionForceDeformation();
    OPS_clearAllSectionRepres();

    // wipe time series
    OPS_clearAllTimeSeries();

    // wipe GeomTransf
    OPS_clearAllCrdTransf();

    // wipe damping
    OPS_clearAllDamping();

    // wipe BeamIntegration
    OPS_clearAllBeamIntegrationRule();

    // wipe limit state curve
    OPS_clearAllLimitCurve();

    // wipe damages model
    OPS_clearAllDamageModel();

    // wipe friction model
    OPS_clearAllFrictionModel();

    // wipe HystereticBackbone
    OPS_clearAllHystereticBackbone();
    OPS_clearAllStiffnessDegradation();
    OPS_clearAllStrengthDegradation();
    OPS_clearAllUnloadingRule();

    // wipe YieldSurface_BC
    OPS_clearAllYieldSurface_BC();

    // wipe CyclicModel
    OPS_clearAllCyclicModel();

}

void
OpenSeesCommands::setFileDatabase(const char* filename)
{
    if (theDatabase != 0) delete theDatabase;
    theDatabase = new FileDatastore(filename, *theDomain, theBroker);
    if (theDatabase == 0) {
	opserr << "WARNING ran out of memory - database File " << filename << endln;
    }
}

/////////////////////////////
//// OpenSees APIs  /// /////
/////////////////////////////
int OPS_GetNumRemainingInputArgs()
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->getNumRemainingInputArgs();
}

int OPS_GetIntInput(int *numData, int*data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    if (numData == 0 || data == 0) return -1;
    return interp->getInt(data, *numData);
}

int OPS_SetIntOutput(int *numData, int*data, bool scalar)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setInt(data, *numData, scalar);
}

int OPS_SetIntListsOutput(std::vector<std::vector<int>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setInt(data);
}

int OPS_SetIntDictOutput(std::map<const char*, int>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setInt(data);
}

int OPS_SetIntDictListOutput(std::map<const char*, std::vector<int>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setInt(data);
}

int OPS_GetDoubleInput(int *numData, double *data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    if (numData == 0 || data == 0) return -1;
    return interp->getDouble(data, *numData);
}

int OPS_GetDoubleListInput(int* size, Vector* data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->getDoubleList(size, data);
}

int OPS_EvalDoubleStringExpression(const char* theExpression, double& current_val) {
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->evalDoubleStringExpression(theExpression, current_val);
}

int OPS_SetDoubleOutput(int *numData, double *data, bool scalar)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setDouble(data, *numData, scalar);
}

int OPS_SetDoubleListsOutput(std::vector<std::vector<double>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setDouble(data);
}

int OPS_SetDoubleDictOutput(std::map<const char* ,double>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setDouble(data);
}

int OPS_SetDoubleDictListOutput(std::map<const char*, std::vector<double>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setDouble(data);
}



const char * OPS_GetString(void)
{
    if (cmds == 0) return "Invalid String Input!";
    DL_Interpreter* interp = cmds->getInterpreter();
    const char* res = interp->getString();
    if (res == 0) {
	return "Invalid String Input!";
    }
    return res;
}

const char * OPS_GetStringFromAll(char* buffer, int len)
{
    if (cmds == 0) return "Invalid String Input!";
    DL_Interpreter* interp = cmds->getInterpreter();
    const char* res = interp->getStringFromAll(buffer, len);
    if (res == 0) {
	return "Invalid String Input!";
    }
    return res;
}

void *OPS_GetVoidPtr(void)
{
    if (cmds == 0) return nullptr;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->getVoidPtr();
}

int OPS_SetString(const char* str)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setString(str);
}

int OPS_SetStringList(std::vector<const char*>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setString(data);
}

int OPS_SetStringLists(std::vector<std::vector<const char*>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setString(data);
}

int OPS_SetStringDict(std::map<const char*, const char*>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setString(data);
}

int OPS_SetStringDictList(std::map<const char*, std::vector<const char*>>& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setString(data);
}

int OPS_SetGenericDict(GenericDict& data)
{
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    return interp->setGenericDict(data);
}

Domain* OPS_GetDomain(void)
{
    if (cmds == 0) return 0;
    return cmds->getDomain();
}

ReliabilityDomain* OPS_GetReliabilityDomain(void) {
  if (cmds == 0) return 0;
  return cmds->getReliabilityDomain();
}

AnalysisModel**
OPS_GetAnalysisModel(void)
{
    if (cmds == 0) return 0;
    return cmds->getAnalysisModel();
}

EquiSolnAlgo** OPS_GetAlgorithm(void) {
    if (cmds == 0) return 0;
    return cmds->getAlgorithmPointer();
}

ConstraintHandler** OPS_GetHandler(void) {
    if (cmds == 0) return 0;
    return cmds->getHandlerPointer();
}

DOF_Numberer** OPS_GetNumberer(void) {
    if (cmds == 0) return 0;
    return cmds->getNumbererPointer();
}

LinearSOE** OPS_GetSOE(void) {
    if (cmds == 0) return 0;
    return cmds->getSOEPointer();
}

EigenSOE** OPS_GetEigenSOE(void) {
    if (cmds == 0) return 0;
    return cmds->getEigenSOEPointer();
}

StaticAnalysis** OPS_GetStaticAnalysis(void) {
    if (cmds == 0) return 0;
    return cmds->getStaticAnalysisPointer();
}

DirectIntegrationAnalysis** OPS_GetTransientAnalysis(void) {
    if (cmds == 0) return 0;
    return cmds->getTransientAnalysisPointer();
}

VariableTimeStepDirectIntegrationAnalysis**
OPS_GetVariableTimeStepTransientAnalysis(void) {
    if (cmds == 0) return 0;
    return cmds->getVariableAnalysisPointer();
}

StaticIntegrator** OPS_GetStaticIntegrator(void) {
    if (cmds == 0) return 0;
    return cmds->getStaticIntegratorPointer();
}

TransientIntegrator** OPS_GetTransientIntegrator(void) {
    if (cmds == 0) return 0;
    return cmds->getTransientIntegratorPointer();
}

ConvergenceTest** OPS_GetTest(void) {
    if (cmds == 0) return 0;
    return cmds->getCTestPointer();
}

int OPS_GetNDF()
{
    if (cmds == 0) return 0;
    return cmds->getNDF();
}

int OPS_GetNDM()
{
    if (cmds == 0) return 0;
    return cmds->getNDM();
}

int OPS_Error(char *errorMessage, int length)
{
    opserr << errorMessage;
    opserr << endln;
    return 0;
}

int OPS_ResetCurrentInputArg(int cArg)
{
    if (cArg == 0) {
	opserr << "WARNING can't reset to argv[0]\n";
	return -1;
    }
    if (cmds == 0) return 0;
    DL_Interpreter* interp = cmds->getInterpreter();
    interp->resetInput(cArg);
    return 0;
}

UniaxialMaterial *OPS_GetUniaxialMaterial(int matTag)
{
    return OPS_getUniaxialMaterial(matTag);
}

int OPS_wipe()
{
    // wipe
    if (cmds != 0) {
	cmds->wipe();
    }

    return 0;
}

int OPS_wipeAnalysis()
{
    // wipe analysis
    if (cmds != 0) {
	cmds->wipeAnalysis();
    }

    return 0;
}

int OPS_model()
{
    // num args
    if(OPS_GetNumRemainingInputArgs() < 3) {
	opserr<<"WARNING insufficient args: model -ndm ndm <-ndf ndf>\n";
	return -1;
    }

    // model type
    const char* modeltype = OPS_GetString();
    if (strcmp(modeltype,"basic")!=0 && strcmp(modeltype,"Basic")!=0 &&
	strcmp(modeltype,"BasicBuilder")!=0 && strcmp(modeltype,"basicBuilder")!=0) {
	opserr<<"WARNING only basic builder is available at this time\n";
	return -1;
    }

    // ndm
    const char* ndmopt = OPS_GetString();
    if (strcmp(ndmopt,"-ndm") != 0) {
	opserr<<"WARNING first option must be -ndm\n";
	return -1;
    }
    int numdata = 1;
    int ndm = 0;
    if (OPS_GetIntInput(&numdata, &ndm) < 0) {
	opserr<<"WARNING failed to read ndm\n";
	return -1;
    }
    if (ndm!=1 && ndm!=2 && ndm!=3) {
	opserr<<"ERROR ndm msut be 1, 2 or 3\n";
	return -1;
    }

    // ndf
    int ndf = 0;
    if (OPS_GetNumRemainingInputArgs() > 1) {
	const char* ndfopt = OPS_GetString();
	if (strcmp(ndfopt,"-ndf") != 0) {
	    opserr<<"WARNING second option must be -ndf\n";
	    return -1;
	}
	if (OPS_GetIntInput(&numdata, &ndf) < 0) {
	    opserr<<"WARNING failed to read ndf\n";
	    return -1;
	}
    }

    // set ndf
    if(ndf <= 0) {
	if (ndm == 1)
	    ndf = 1;
	else if (ndm == 2)
	    ndf = 3;
	else if (ndm == 3)
	    ndf = 6;
    }

    // set ndm and ndf
    if (cmds != 0) {
	cmds->setNDF(ndf);
	cmds->setNDM(ndm);
    }

    return 0;
}

int OPS_System()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: system type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();
    cmds->setSolverName(type);   // Ladruno: profiler run-header solver name

    // create soe
    LinearSOE* theSOE = 0;

    if ((strcmp(type,"BandGeneral") == 0) || (strcmp(type,"BandGEN") == 0)
    	|| (strcmp(type,"BandGen") == 0)){
	// BAND GENERAL SOE & SOLVER
    	theSOE = (LinearSOE*)OPS_BandGenLinLapack();

    } else if (strcmp(type,"BandSPD") == 0) {
	// BAND SPD SOE & SOLVER
    	theSOE = (LinearSOE*)OPS_BandSPDLinLapack();

    } else if (strcmp(type,"Diagonal") == 0) {
	// Diagonal SOE & SOLVER
	theSOE = (LinearSOE*)OPS_DiagonalDirectSolver();


    } else if (strcmp(type,"MPIDiagonal") == 0) {
#ifdef _PARALLEL_INTERPRETERS
        MPIDiagonalSolver* theSolver = new MPIDiagonalSolver();
        theSOE = new MPIDiagonalSOE(*theSolver);
        setMPIDSOEFlag = true;
#else
	// Diagonal SOE & SOLVER
	theSOE = (LinearSOE*)OPS_DiagonalDirectSolver();
#endif

    } else if (strcmp(type,"SProfileSPD") == 0) {
	// PROFILE SPD SOE * SOLVER
	// now must determine the type of solver to create from rest of args
	theSOE = (LinearSOE*)OPS_SProfileSPDLinSolver();

    } else if (strcmp(type, "ProfileSPD") == 0) {

	theSOE = (LinearSOE*)OPS_ProfileSPDLinDirectSolver();

#ifdef _PARALLEL_INTERPRETERS
    } else if (strcmp(type, "ParallelProfileSPD") == 0) {
        ProfileSPDLinSolver* theSolver = new ProfileSPDLinDirectSolver();
        DistributedProfileSPDLinSOE* theParallelSOE = new DistributedProfileSPDLinSOE(*theSolver);
        theSOE = theParallelSOE;
        auto theMachineBroker = cmds->getMachineBroker();
        auto rank = theMachineBroker->getPID();
        auto numChannels = cmds->getNumChannels();
        auto theChannels = cmds->getChannels();
        theParallelSOE->setProcessID(rank);
        theParallelSOE->setChannels(numChannels, theChannels);
    
#endif

    } else if (strcmp(type, "PFEM") == 0) {
	// PFEM SOE & SOLVER

	if(OPS_GetNumRemainingInputArgs() < 1) {
	    theSOE = (LinearSOE*)OPS_PFEMSolver_Umfpack();
	} else {

	    const char* type = OPS_GetString();

	    if(strcmp(type, "-compressible") == 0) {

		theSOE = (LinearSOE*)OPS_PFEMCompressibleSolver();
#ifdef _MUMPS
	    } else if(strcmp(type, "-mumps") == 0) {
		
	    	theSOE = (LinearSOE*)OPS_PFEMSolver_Mumps();
#endif
	    } else if (strcmp(type, "-umfpack") == 0) {
	    theSOE = (LinearSOE*)OPS_PFEMSolver_Umfpack();
        }
	}


    } else if (strcmp(type,"PythonSparse") == 0) {

        LinearSOE *pythonSOE = static_cast<LinearSOE *>(OPS_SparsePythonSolver());
        if (pythonSOE == nullptr) {
            return -1;
        }

        theSOE = pythonSOE;

    } else if ((strcmp(type,"SparseGeneral") == 0) ||
	       (strcmp(type,"SuperLU") == 0) ||
	       (strcmp(type,"SparseGEN") == 0)) {

	// SPARSE GENERAL SOE * SOLVER
	theSOE = (LinearSOE*)OPS_SuperLUSolver();


    } else if ((strcmp(type,"SparseSPD") == 0) || (strcmp(type,"SparseSYM") == 0)) {
	// now must determine the type of solver to create from rest of args
	theSOE = (LinearSOE*)OPS_SymSparseLinSolver();

    } else if (strcmp(type, "UmfPack") == 0 || strcmp(type, "Umfpack") == 0) {

	theSOE = (LinearSOE*)OPS_UmfpackGenLinSolver();

    } else if (strcmp(type,"FullGeneral") == 0) {
	// now must determine the type of solver to create from rest of args
	theSOE = (LinearSOE*)OPS_FullGenLinLapackSolver();

    } else if (strcmp(type,"Petsc") == 0) {
	    
#ifdef _MUMPS
    } else if (strcmp(type,"Mumps") == 0) {
        theSOE = (LinearSOE*)OPS_MumpsSolver();
#endif
#ifdef _PARDISO
    // Ladruno ADR-75 P1b: `system Pardiso` — threaded MKL PARDISO for desktop.
    } else if (strcmp(type,"Pardiso") == 0 || strcmp(type,"PARDISO") == 0) {
        theSOE = (LinearSOE*)OPS_PARDISOGenLinSolver();
#endif
#ifdef _ITPACK
    } else if (strcmp(type,"Itpack") == 0) {
        theSOE = (LinearSOE*)OPS_ItpackLinSolver();
#endif
    } else {
    	opserr<<"WARNING unknown system type "<<type<<"\n";
    	return -1;
    }

    // Ladruno WP-172: a null factory result must be an ERROR (the ADR-76 /
    // WP-171 shape). This used to fall through to setX(0) + `return 0`: no
    // Python exception, and setX(0) NULLED the global, so the next `analysis`
    // silently built a default system.
    if (theSOE == 0) {
	opserr << "WARNING failed to create the system - previous system left unchanged\n";
	return -1;
    }

    // set soe
    if (cmds != 0) {
	cmds->setSOE(theSOE);
    }

    return 0;
}

int OPS_Numberer()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: numberer type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();

    // create numberer
    DOF_Numberer *theNumberer = 0;
    if (strcmp(type,"Plain") == 0) {

    	theNumberer = (DOF_Numberer*)OPS_PlainNumberer();

    } else if (strcmp(type,"RCM") == 0) {

    	RCM *theRCM = new RCM(false);
    	theNumberer = new DOF_Numberer(*theRCM);

    } else if (strcmp(type,"AMD") == 0) {

        AMD *theAMD = new AMD();
        theNumberer = new DOF_Numberer(*theAMD);
    } else if (strcmp(type, "ParallelPlain") == 0) {

        theNumberer = (DOF_Numberer*)OPS_ParallelNumberer();

    } else if (strcmp(type, "ParallelRCM") == 0) {

        theNumberer = (DOF_Numberer*)OPS_ParallelRCM();

    // Ladruno (ADR-74): the O(V) numberer verbs (N1 = delegate, G1-gated)
    } else if (strcmp(type, "LadrunoParallelRCM") == 0) {

        theNumberer = (DOF_Numberer*)OPS_LadrunoParallelRCM();

    } else if (strcmp(type, "LadrunoParallelPlain") == 0) {

        theNumberer = (DOF_Numberer*)OPS_LadrunoParallelPlain();

    } else {
    	opserr<<"WARNING unknown numberer type "<<type<<"\n";
    	return -1;
    }

    // Ladruno WP-172: a null factory result must be an ERROR (the ADR-76 /
    // WP-171 shape). This used to fall through to setX(0) + `return 0`: no
    // Python exception, and setX(0) NULLED the global, so the next `analysis`
    // silently built a default numberer.
    if (theNumberer == 0) {
	opserr << "WARNING failed to create the numberer - previous numberer left unchanged\n";
	return -1;
    }

    // set numberer
    if (cmds != 0) {
	cmds->setNumberer(theNumberer);
    }

    return 0;
}

int OPS_ConstraintHandler()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: constraints type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();

    // create handler
    ConstraintHandler* theHandler = 0;
    if (strcmp(type,"Plain") == 0) {

    	theHandler = (ConstraintHandler*)OPS_PlainHandler();

    } else if (strcmp(type,"Penalty") == 0) {

    	theHandler = (ConstraintHandler*)OPS_PenaltyConstraintHandler();

    } else if (strcmp(type,"Lagrange") == 0) {

    	theHandler = (ConstraintHandler*)OPS_LagrangeConstraintHandler();

    } else if (strcmp(type,"Transformation") == 0) {
    	theHandler = (ConstraintHandler*)OPS_TransformationConstraintHandler();

    } else if (strcmp(type,"Auto") == 0) {
    	theHandler = (ConstraintHandler*)OPS_AutoConstraintHandler();

    } else if (strcmp(type,"LadrunoProjection") == 0) {   // Ladruno: ADR-30
    	extern void *OPS_LadrunoProjectionHandler(void);
    	theHandler = (ConstraintHandler*)OPS_LadrunoProjectionHandler();

    } else if (strcmp(type,"LadrunoContact") == 0) {   // Ladruno: ADR-39
    	extern void *OPS_LadrunoContactHandler(void);
    	theHandler = (ConstraintHandler*)OPS_LadrunoContactHandler();

    } else {
    	opserr<<"WARNING unknown ConstraintHandler type "<<type<<"\n";
    	return -1;
    }

    // Ladruno WP-172: a null factory result must be an ERROR (the ADR-76 /
    // WP-171 shape). This used to fall through to setX(0) + `return 0`: no
    // Python exception, and setX(0) NULLED the global, so the next `analysis`
    // silently built a default constraint handler.
    if (theHandler == 0) {
	opserr << "WARNING failed to create the constraint handler - previous constraint handler left unchanged\n";
	return -1;
    }

    // set handler
    if (cmds != 0) {
	cmds->setHandler(theHandler);
    }

    return 0;
}

int OPS_CTest()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: test type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();

    // create ctest
    ConvergenceTest* theTest = 0;
    if (strcmp(type,"NormDispAndUnbalance") == 0) {
	theTest = (ConvergenceTest*)OPS_NormDispAndUnbalance();

    } else if (strcmp(type,"NormDispOrUnbalance") == 0) {
	theTest = (ConvergenceTest*)OPS_NormDispOrUnbalance();

    } else if (strcmp(type,"PFEM") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestPFEM();

    } else if (strcmp(type,"FixedNumIter") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestFixedNumIter();

    } else if (strcmp(type,"NormUnbalance") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestNormUnbalance();

    } else if (strcmp(type,"LadrunoStabilizedUnbalance") == 0) {   // Ladruno
	theTest = (ConvergenceTest*)OPS_LadrunoStabilizedUnbalance();

    } else if (strcmp(type,"NormDispIncr") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestNormDispIncr();

    } else if (strcmp(type,"EnergyIncr") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestEnergyIncr();

    } else if (strcmp(type,"RelativeNormUnbalance") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestRelativeNormUnbalance();


    } else if (strcmp(type,"RelativeNormDispIncr") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestRelativeNormDispIncr();

    } else if (strcmp(type,"RelativeEnergyIncr") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestRelativeEnergyIncr();

    } else if (strcmp(type,"RelativeTotalNormDispIncr") == 0) {
	theTest = (ConvergenceTest*)OPS_CTestRelativeTotalNormDispIncr();

    } else {

	opserr<<"WARNING unknown CTest type "<<type<<"\n";
    	return -1;
    }

    // Ladruno WP-172: a null factory result must be an ERROR (the ADR-76 /
    // WP-171 shape). This used to fall through to setX(0) + `return 0`: no
    // Python exception, and setX(0) NULLED the global, so the next `analysis`
    // silently built a default convergence test.
    if (theTest == 0) {
	opserr << "WARNING failed to create the convergence test - previous convergence test left unchanged\n";
	return -1;
    }

    // set test
    if (cmds != 0) {
	cmds->setCTest(theTest);
    }

    return 0;
}

int OPS_Integrator()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: integrator type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();
    cmds->setIntegratorName(type);   // Ladruno: profiler run-header integrator name

    // create integrator
    StaticIntegrator* si = 0;
    TransientIntegrator* ti = 0;
    if (strcmp(type,"LoadControl") == 0) {

	si = (StaticIntegrator*)OPS_LoadControlIntegrator();

    } else if (strcmp(type,"DisplacementControl") == 0) {

	si = (StaticIntegrator*)OPS_DisplacementControlIntegrator();

    } else if (strcmp(type,"ParallelDisplacementControl") == 0) {

        si = (StaticIntegrator*)OPS_ParallelDisplacementControl();

    } else if (strcmp(type,"ArcLength") == 0) {
	si = (StaticIntegrator*)OPS_ArcLength();

    } else if (strcmp(type,"LadrunoArcLength") == 0) {   // Ladruno
	si = (StaticIntegrator*)OPS_LadrunoArcLength();

    } else if (strcmp(type,"LadrunoLoadControl") == 0) {   // Ladruno (ADR-80 S1)
	si = (StaticIntegrator*)OPS_LadrunoLoadControl();

    } else if (strcmp(type,"LadrunoIndirectControl") == 0) {   // Ladruno
	si = (StaticIntegrator*)OPS_LadrunoIndirectControl();

    } else if (strcmp(type,"ArcLength1") == 0) {
	si = (StaticIntegrator*)OPS_ArcLength1();

    } else if (strcmp(type,"HSConstraint") == 0) {
	si = (StaticIntegrator*)OPS_HSConstraint();

    } else if (strcmp(type,"MinUnbalDispNorm") == 0) {
	si = (StaticIntegrator*)OPS_MinUnbalDispNorm();

    } else if (strcmp(type,"HarmonicSteadyState") == 0 || strcmp(type,"HarmonicSS") == 0) {
	si = (StaticIntegrator*)OPS_HarmonicSteadyState();

    } else if (strcmp(type,"Newmark") == 0) {
	ti = (TransientIntegrator*)OPS_Newmark();

    } else if (strcmp(type,"GimmeMCK") == 0 || strcmp(type,"ZZTop") == 0) {
	ti = (TransientIntegrator*)OPS_GimmeMCK();

    } else if (strcmp(type,"TRBDF2") == 0 || strcmp(type,"Bathe") == 0) {
	ti = (TransientIntegrator*)OPS_TRBDF2();

    } else if (strcmp(type,"TRBDF3") == 0 || strcmp(type,"Bathe3") == 0) {
	ti = (TransientIntegrator*)OPS_TRBDF3();

    } else if (strcmp(type,"Houbolt") == 0) {
	ti = (TransientIntegrator*)OPS_Houbolt();

    } else if (strcmp(type,"BackwardEuler") == 0) {
	ti = (TransientIntegrator*)OPS_BackwardEuler();

    } else if (strcmp(type,"PFEM") == 0) {
	ti = (TransientIntegrator*)OPS_PFEMIntegrator();

    } else if (strcmp(type,"NewmarkExplicit") == 0) {
	ti = (TransientIntegrator*)OPS_NewmarkExplicit();

    } else if (strcmp(type,"NewmarkHSIncrLimit") == 0) {
	ti = (TransientIntegrator*)OPS_NewmarkHSIncrLimit();

    } else if (strcmp(type,"NewmarkHSIncrReduct") == 0) {
	ti = (TransientIntegrator*)OPS_NewmarkHSIncrReduct();

    } else if (strcmp(type,"NewmarkHSFixedNumIter") == 0) {
	ti = (TransientIntegrator*)OPS_NewmarkHSFixedNumIter();

    } else if (strcmp(type,"HHT") == 0) {
	ti = (TransientIntegrator*)OPS_HHT();

    } else if (strcmp(type,"LadrunoHHT") == 0) {   // Ladruno (ADR-52 W3-I2): sensitivity/DDM HHT
	ti = (TransientIntegrator*)OPS_LadrunoHHT();

    } else if (strcmp(type,"LadrunoGeneralizedAlpha") == 0) {   // Ladruno (ADR-52 W3-I2): sensitivity/DDM generalized-alpha
	ti = (TransientIntegrator*)OPS_LadrunoGeneralizedAlpha();

    } else if (strcmp(type,"HHT_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHT_TP();

    } else if (strcmp(type,"HHTGeneralized") == 0) {
	ti = (TransientIntegrator*)OPS_HHTGeneralized();

    } else if (strcmp(type,"HHTGeneralized_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTGeneralized_TP();

    } else if (strcmp(type,"HHTExplicit") == 0) {
	ti = (TransientIntegrator*)OPS_HHTExplicit();

    } else if (strcmp(type,"HHTExplicit_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTExplicit_TP();

    } else if (strcmp(type,"HHTGeneralizedExplicit") == 0) {
	ti = (TransientIntegrator*)OPS_HHTGeneralizedExplicit();

    } else if (strcmp(type,"HHTGeneralizedExplicit_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTGeneralizedExplicit_TP();

    } else if (strcmp(type,"HHTHSIncrLimit") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSIncrLimit();

    } else if (strcmp(type,"HHTHSIncrLimit_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSIncrLimit_TP();

    } else if (strcmp(type,"HHTHSIncrReduct") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSIncrReduct();

    } else if (strcmp(type,"HHTHSIncrReduct_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSIncrReduct_TP();

    } else if (strcmp(type,"HHTHSFixedNumIter") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSFixedNumIter();

    } else if (strcmp(type,"HHTHSFixedNumIter_TP") == 0) {
	ti = (TransientIntegrator*)OPS_HHTHSFixedNumIter_TP();

    } else if (strcmp(type,"GeneralizedAlpha") == 0) {
	ti = (TransientIntegrator*)OPS_GeneralizedAlpha();

    } else if (strcmp(type,"KRAlphaExplicit") == 0) {
	ti = (TransientIntegrator*)OPS_KRAlphaExplicit();

    } else if (strcmp(type,"KRAlphaExplicit_TP") == 0) {
	ti = (TransientIntegrator*)OPS_KRAlphaExplicit_TP();

    } else if (strcmp(type,"AlphaOS") == 0) {
	ti = (TransientIntegrator*)OPS_AlphaOS();

    } else if (strcmp(type,"AlphaOS_TP") == 0) {
	ti = (TransientIntegrator*)OPS_AlphaOS_TP();

    } else if (strcmp(type,"AlphaOSGeneralized") == 0) {
	ti = (TransientIntegrator*)OPS_AlphaOSGeneralized();

    } else if (strcmp(type,"AlphaOSGeneralized_TP") == 0) {
	ti = (TransientIntegrator*)OPS_AlphaOSGeneralized_TP();

    } else if (strcmp(type,"Collocation") == 0) {
	ti = (TransientIntegrator*)OPS_Collocation();

    } else if (strcmp(type,"CollocationHSIncrReduct") == 0) {
	ti = (TransientIntegrator*)OPS_CollocationHSIncrReduct();

    } else if (strcmp(type,"CollocationHSIncrLimit") == 0) {
	ti = (TransientIntegrator*)OPS_CollocationHSIncrLimit();

    } else if (strcmp(type,"CollocationHSFixedNumIter") == 0) {
	ti = (TransientIntegrator*)OPS_CollocationHSFixedNumIter();

    } else if (strcmp(type,"Newmark1") == 0) {
	ti = (TransientIntegrator*)OPS_Newmark1();

    } else if (strcmp(type,"WilsonTheta") == 0) {
	ti = (TransientIntegrator*)OPS_WilsonTheta();

    } else if (strcmp(type,"CentralDifference") == 0) {
	ti = (TransientIntegrator*)OPS_CentralDifference();

    } else if (strcmp(type,"CentralDifferenceAlternative") == 0) {
	ti = (TransientIntegrator*)OPS_CentralDifferenceAlternative();

    } else if (strcmp(type,"CentralDifferenceNoDamping") == 0) {
	ti = (TransientIntegrator*)OPS_CentralDifferenceNoDamping();

	} else if (strcmp(type, "ExplicitDifference") == 0) {
    ti = (TransientIntegrator*)OPS_ExplicitDifference();

    } else if (strcmp(type, "ExplicitBathe") == 0) {
	ti = (TransientIntegrator*)OPS_ExplicitBathe();

    } else if (strcmp(type, "ExplicitBatheLNVD") == 0) {
	ti = (TransientIntegrator*)OPS_ExplicitBatheLNVD();

    } else if (strcmp(type, "CentralDifferenceLadruno") == 0) {
	ti = (TransientIntegrator*)OPS_CentralDifferenceLadruno();

    } else if (strcmp(type, "CentralDifferenceSMS") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_CentralDifferenceSMS();

    } else if (strcmp(type, "CentralDifferenceSMSConsistent") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_CentralDifferenceSMSConsistent();

    } else if (strcmp(type, "ExplicitBatheSMS") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_ExplicitBatheSMS();

    } else if (strcmp(type, "ExplicitBatheSMSConsistent") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_ExplicitBatheSMSConsistent();

    } else if (strcmp(type, "ExplicitBatheLNVDSMS") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_ExplicitBatheLNVDSMS();

    } else if (strcmp(type, "ExplicitBatheLNVDSMSConsistent") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_ExplicitBatheLNVDSMSConsistent();

    } else if (strcmp(type, "LadrunoDynamicRelaxation") == 0) {   // Ladruno
	ti = (TransientIntegrator*)OPS_LadrunoDynamicRelaxation();

    } else {
	opserr<<"WARNING unknown integrator type "<<type<<"\n";
    }

    // Ladruno WP-171: a null factory result must be an ERROR -- the ADR-76 fix
    // OPS_Algorithm got, applied to integrators. This used to fall through to
    // `return 0`, so openseespy raised nothing for a refused integrator (e.g.
    // `ExplicitBathe 0.54 -lnvd 1.5`) and the PREVIOUS integrator silently stayed
    // in force. Every factory and the unknown-type branch reach this one check.
    if (si == 0 && ti == 0) {
	opserr << "WARNING failed to create the integrator - previous integrator left unchanged\n";
	return -1;
    }

    // set integrator
    if (si != 0) {
	if (cmds != 0) {
	    cmds->setStaticIntegrator(si);
	}
    } else if (ti != 0) {
	if (cmds != 0) {
	    cmds->setTransientIntegrator(ti);
	}
    }

    return 0;
}

int OPS_Algorithm()
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "WARNING insufficient args: algorithm type ...\n";
    	return -1;
    }

    const char* type = OPS_GetString();
    cmds->setAlgorithmName(type);   // Ladruno: profiler run-header algorithm name

    // create algorithm
    EquiSolnAlgo* theAlgo = 0;
    if (strcmp(type, "Linear") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_LinearAlgorithm();

    } else if (strcmp(type, "Newton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_NewtonRaphsonAlgorithm();

    } else if (strcmp(type, "ModifiedNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_ModifiedNewton();

    } else if (strcmp(type, "KrylovNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_KrylovNewton();

    } else if (strcmp(type, "RaphsonNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_RaphsonNewton();

    } else if (strcmp(type, "MillerNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_MillerNewton();

    } else if (strcmp(type, "SecantNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_SecantNewton();

    } else if (strcmp(type, "PeriodicNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_PeriodicNewton();

    } else if (strcmp(type, "ExpressNewton") == 0) {
	theAlgo = (EquiSolnAlgo*) OPS_ExpressNewton();	

    } else if (strcmp(type, "Broyden") == 0) {
	theAlgo = (EquiSolnAlgo*)OPS_Broyden();

    } else if (strcmp(type, "BFGS") == 0) {
	theAlgo = (EquiSolnAlgo*)OPS_BFGS();

    } else if (strcmp(type, "NewtonLineSearch") == 0) {
	theAlgo = (EquiSolnAlgo*)OPS_NewtonLineSearch();

    } else {
	opserr<<"WARNING unknown algorithm type "<<type<<"\n";
    }

    // Ladruno ADR-76 (adversarial review): a null factory result must be an ERROR.
    //
    // This used to fall through to `return 0`, i.e. openseespy reported SUCCESS
    // while silently leaving the PREVIOUS algorithm in force — a wrong-answer
    // path with no Python exception. Every algorithm factory can return null on
    // a bad option (OPS_ModifiedNewton, OPS_NewtonRaphsonAlgorithm:85,
    // OPS_ExpressNewton:64/71, ...), so fixing it HERE closes the hole for all of
    // them at once. The classic Tcl path never had this bug — commands.cpp:4469
    // already does `if (theNewtonAlgo == 0) return TCL_ERROR` — so this restores
    // parity rather than inventing a new behaviour.
    if (theAlgo == 0) {
	opserr << "WARNING failed to create the algorithm - previous algorithm left unchanged\n";
	return -1;
    }
    if (cmds != 0) {
	cmds->setAlgorithm(theAlgo);
    }

    return 0;
}

int OPS_Analysis() {
  if (OPS_GetNumRemainingInputArgs() < 1) {
    opserr << "WARNING insufficient args: analysis type ...\n";
    return -1;
  }

  const char* type = OPS_GetString();
  bool suppressWarnings = false;
  if (OPS_GetNumRemainingInputArgs() > 0) {
    const char* opt = OPS_GetString();
    if (strcmp(opt, "-noWarnings") == 0) {
        suppressWarnings = true;
    } else {
        OPS_ResetCurrentInputArg(-1);
    }
  }

  // create analysis
  if (strcmp(type, "Static") == 0) {
    if (cmds != 0) {
      cmds->setStaticAnalysis(suppressWarnings);
    }
  } else if (strcmp(type, "Transient") == 0) {
    if (cmds != 0) {
      cmds->setTransientAnalysis(suppressWarnings);
    }
  } else if (strcmp(type, "PFEM") == 0) {
    if (cmds != 0) {
      if (cmds->setPFEMAnalysis(suppressWarnings) < 0) {
        return -1;
      }
    }
  } else if (strcmp(type, "VariableTimeStepTransient") == 0 ||
             (strcmp(type, "TransientWithVariableTimeStep") ==
              0) ||
             (strcmp(type, "VariableTransient") == 0)) {
    if (cmds != 0) {
      cmds->setVariableAnalysis(suppressWarnings);
    }

  } else {
    opserr << "WARNING unknown analysis type " << type << "\n";
    return -1;   // Ladruno WP-172: was `return 0` -- openseespy raised nothing and the
                 // previous analysis silently stayed in force
  }

  return 0;
}

int OPS_analyze() {
  if (cmds == 0) return 0;

  int result = 0;
  StaticAnalysis* theStaticAnalysis = cmds->getStaticAnalysis();
  TransientAnalysis* theTransientAnalysis =
      cmds->getTransientAnalysis();
  PFEMAnalysis* thePFEMAnalysis = cmds->getPFEMAnalysis();

  if (theStaticAnalysis != 0) {
    if (OPS_GetNumRemainingInputArgs() < 1) {
      opserr << "WARNING insufficient args: analyze numIncr "
                "<-noFlush> ...\n";
      return -1;
    }
    int numIncr;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &numIncr) < 0) {
      opserr << "WARNING: invalid numIncr\n";
      return -1;
    }

    bool flush = true;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const char* opt = OPS_GetString();
      if (strcmp(opt, "-noFlush") == 0) {
        flush = false;
      }
    }
    result = theStaticAnalysis->analyze(numIncr, flush);

  } else if (thePFEMAnalysis != 0) {
    bool flush = true;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const char* opt = OPS_GetString();
      if (strcmp(opt, "-noFlush") == 0) {
        flush = false;
      }
    }
    result = thePFEMAnalysis->analyze(flush);

  } else if (theTransientAnalysis != 0) {
    if (OPS_GetNumRemainingInputArgs() < 2) {
      opserr << "WARNING insufficient args: analyze numIncr deltaT "
                "...\n";
      return -1;
    }
    int numIncr;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &numIncr) < 0) {
      opserr << "WARNING: invalid numIncr\n";
      return -1;
    }

    double dt;
    if (OPS_GetDoubleInput(&numdata, &dt) < 0) {
      opserr << "WARNING: invalid dt\n";
      return -1;
    }
    ops_Dt = dt;

    if (OPS_GetNumRemainingInputArgs() == 0) {
      result = theTransientAnalysis->analyze(numIncr, dt, true);
    } else if (OPS_GetNumRemainingInputArgs() == 1) {
      bool flush = true;
      if (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetString();
        if (strcmp(opt, "-noFlush") == 0) {
            flush = false;
        }
      }
      result = theTransientAnalysis->analyze(numIncr, dt, flush);

    } else if (OPS_GetNumRemainingInputArgs() < 3) {
      opserr << "WARNING insufficient args for variable transient "
                "need: dtMin dtMax Jd \n";
      opserr << "n_args" << OPS_GetNumRemainingInputArgs() << "\n";
      return -1;

    } else {
      double dtMin;
      if (OPS_GetDoubleInput(&numdata, &dtMin) < 0) {
        opserr << "WARNING: invalid dtMin\n";
        return -1;
      }
      double dtMax;
      if (OPS_GetDoubleInput(&numdata, &dtMax) < 0) {
        opserr << "WARNING: invalid dtMax\n";
        return -1;
      }
      int Jd;
      if (OPS_GetIntInput(&numdata, &Jd) < 0) {
        opserr << "WARNING: invalid Jd\n";
        return -1;
      }
      bool flush = true;
      if (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetString();
        if (strcmp(opt, "-noFlush") == 0) {
            flush = false;
        }
      }
      // Included getVariableAnalysis here as dont need it except
      // for here. and analyze() is called a lot.
      VariableTimeStepDirectIntegrationAnalysis*
          theVariableTimeStepTransientAnalysis =
              cmds->getVariableAnalysis();
      result = theVariableTimeStepTransientAnalysis->analyze(
          numIncr, dt, dtMin, dtMax, Jd, flush);
    }
  } else {
    opserr << "WARNING No Analysis type has been specified \n";
    return -1;
  }

  if (result < 0) {
    opserr << "OpenSees > analyze failed, returned: " << result
           << " error flag\n";
  }

  int numdata = 1;
  if (OPS_SetIntOutput(&numdata, &result, true) < 0) {
    opserr << "WARNING failed to set output\n";
    return -1;
  }

  return 0;
}

// Ladruno ADR43: eigen -feast fmin fmax [-m0 n] [-nq n] [-tol exp]
//                       [-maxiter n] [-verbose] [-certify] [-blockZGate]
//                       [-rci]
// -certify (P2): also count the band content via Sturm/inertia (PARDISO
// LDL^T negative pivots at the two band edges) and REFUSE on mismatch with
// FEAST's count — the independent completeness certificate.
// Band-targeted FEAST eigen: returns ALL modes with f in [fmin, fmax] Hz
// (lambda band = (2*pi*f)^2 internally). The band defines the count — the
// found-mode reconcile lives in OpenSeesCommands::eigen. The subspace cap
// m0 (0 = stochastic auto-seed) also caps the analysis-side mode loop.
static int OPS_eigenFeast()
{
    double fmin, fmax;
    int numdata = 1;
    if (OPS_GetDoubleInput(&numdata, &fmin) < 0 ||
	OPS_GetNumRemainingInputArgs() < 1 ||
	OPS_GetDoubleInput(&numdata, &fmax) < 0) {
	opserr << "WARNING eigen -feast fmin fmax - need the frequency band "
	       << "(Hz)\n";
	return -1;
    }
    if (fmin < 0.0 || fmax <= fmin) {
	opserr << "WARNING eigen -feast: invalid band [" << fmin << ", "
	       << fmax << "] Hz - need 0 <= fmin < fmax\n";
	return -1;
    }

    int m0 = 0, nq = 0, maxRefine = 0;
    double tolExp = 0.0;
    bool verbose = false;
    bool certify = false;
    bool blockZGate = false;   // Ladruno ADR43 P3b
    bool rci = false;          // Ladruno ADR43 P3c
    bool traceStop = false; // Ladruno WP-203
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();
	if (strcmp(flag, "-m0") == 0 && OPS_GetNumRemainingInputArgs() > 0) {
	    if (OPS_GetIntInput(&numdata, &m0) < 0 || m0 < 1) {
		opserr << "WARNING eigen -feast: bad -m0 value\n";
		return -1;
	    }
	} else if (strcmp(flag, "-nq") == 0 &&
		   OPS_GetNumRemainingInputArgs() > 0) {
	    if (OPS_GetIntInput(&numdata, &nq) < 0 || nq < 2) {
		opserr << "WARNING eigen -feast: bad -nq value\n";
		return -1;
	    }
	} else if (strcmp(flag, "-tol") == 0 &&
		   OPS_GetNumRemainingInputArgs() > 0) {
	    // the value is the stopping EXPONENT (fpm[2] = 10^-exp): a raw
	    // tolerance like 1e-8 would int-truncate to 0 and silently mean
	    // 10^0 = 1 — refuse anything below 1
	    if (OPS_GetDoubleInput(&numdata, &tolExp) < 0 || tolExp < 1.0) {
		opserr << "WARNING eigen -feast: -tol takes the stopping "
		       << "EXPONENT (e.g. 12 for a 1e-12 trace tolerance), "
		       << "not a raw tolerance\n";
		return -1;
	    }
	} else if (strcmp(flag, "-maxiter") == 0 &&
		   OPS_GetNumRemainingInputArgs() > 0) {
	    if (OPS_GetIntInput(&numdata, &maxRefine) < 0 || maxRefine < 1) {
		opserr << "WARNING eigen -feast: bad -maxiter value\n";
		return -1;
	    }
	} else if (strcmp(flag, "-verbose") == 0) {
	    verbose = true;
	} else if (strcmp(flag, "-certify") == 0) {
	    certify = true;
	} else if (strcmp(flag, "-blockZGate") == 0) {
	    // Ladruno ADR43 P3b: block-real complex-shift solve self-test
	    // (sweeps the contour flattening Im(z) -> 0 on the SOE's own CSR
	    // and refuses if the 2n block-real solve degrades; see the ADR)
	    blockZGate = true;
	} else if (strcmp(flag, "-traceStop") == 0) {
	    // Ladruno WP-203: stop on MKL's trace criterion (fpm(6)=0) instead
	    // of the relative residual (the default; see FeastEigenSolver::solve)
	    traceStop = true;
	} else if (strcmp(flag, "-rci") == 0) {
	    // Ladruno ADR43 P3c: drive FEAST through the dfeast_srci RCI with
	    // the block-real kernel as the inner contour solve (the seam the
	    // MPI rung distributes); eigenpairs match the driver path
	    rci = true;
	} else {
	    opserr << "WARNING eigen -feast: unknown option '" << flag
		   << "'\n";
	    return -1;
	}
    }

    FeastEigenSolver* theSolver = new FeastEigenSolver();
    FeastEigenSOE* theSOE = new FeastEigenSOE(*theSolver);
    const double twoPi = 8.0 * atan(1.0);
    const double eminL = (twoPi * fmin) * (twoPi * fmin);
    const double emaxL = (twoPi * fmax) * (twoPi * fmax);
    theSOE->setBand(eminL, emaxL);
    if (m0 > 0)        theSOE->setSubspaceSize(m0);
    if (nq > 0)        theSOE->setNumQuad(nq);
    if (tolExp > 0.0)  theSOE->setTol(tolExp);
    if (maxRefine > 0) theSOE->setMaxRefine(maxRefine);
    theSOE->setVerbose(verbose);
    theSOE->setCertify(certify);
    theSOE->setBlockZGate(blockZGate);   // Ladruno ADR43 P3b
    theSOE->setRci(rci);                 // Ladruno ADR43 P3c
    theSOE->setTraceStop(traceStop); // Ladruno WP-203

    // analysis-side mode-loop cap; the reconcile trims to the found count.
    // NOT tied to m0: m0 is the FEAST subspace SEED (auto-enlarged on
    // saturation) — capping the report at a small user m0 would silently
    // defeat the enlargement (found by the saturation gate test).
    cmds->setNumEigen((m0 > 128) ? m0 : 128);

    if (cmds->eigen(EigenSOE_TAGS_FeastEigenSOE, 0.0, true, true,
		    theSOE) < 0) {
	opserr << "WARNING eigen -feast: analysis failed\n";
	return -1;
    }
    return 0;
}

#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
// LADRUNO ADR 1000: the independent two-level CMS command consumes every
// remaining token, including the final numModes, through its tested parser.
static int OPS_eigenLadrunoCMS()
{
    std::vector<std::string> arguments;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        char argumentBuffer[128];
        const char *argument = OPS_GetStringFromAll(
            argumentBuffer, static_cast<int>(sizeof(argumentBuffer)));
        if (argument == nullptr) {
            opserr << "WARNING eigen -ladrunoCMS: invalid argument type" << endln;
            return -1;
        }
        arguments.emplace_back(argument);
    }
    ladruno_cms::Options options;
    int numberOfModes = 0;
    std::string message;
    if (ladruno_cms::parseCommandOptions(
            arguments, options, numberOfModes, message) < 0) {
        opserr << "WARNING eigen -ladrunoCMS: " << message.c_str() << endln;
        return -1;
    }
    int worldSize = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &worldSize);
    if (options.validate(worldSize, numberOfModes, message) < 0) {
        opserr << "WARNING eigen -ladrunoCMS: " << message.c_str() << endln;
        return -1;
    }
    LadrunoCMSEigenSolver *solver = new LadrunoCMSEigenSolver();
    LadrunoCMSEigenSOE *soe = new LadrunoCMSEigenSOE(*solver, options);
    cmds->setNumEigen(numberOfModes);
    if (cmds->eigen(EigenSOE_TAGS_LadrunoCMS, 0.0, true, true, soe) < 0) {
        opserr << "WARNING eigen -ladrunoCMS: analysis failed" << endln;
        return -1;
    }
    return 0;
}
#endif

int OPS_eigenAnalysis()
{
    static bool warning_displayed = false;

    // make sure at least one other argument to contain type of system
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING want - eigen <type> numModes?\n";
	return -1;
    }

    // 0 - frequency/generalized (default),1 - standard, 2 - buckling
    bool generalizedAlgo = true;


    int typeSolver = EigenSOE_TAGS_ArpackSOE;
    double shift = 0.0;
    bool findSmallest = true;

    // Check type of eigenvalue analysis
    bool pythonSparseEigen = false;
    EigenSOE *providedEigenSOE = 0;

    while (OPS_GetNumRemainingInputArgs() > 1) {

	const char* type = OPS_GetString();

	if ((strcmp(type,"frequency") == 0) ||
	    (strcmp(type,"-frequency") == 0) ||
	    (strcmp(type,"generalized") == 0) ||
	    (strcmp(type,"-generalized") == 0))
	    generalizedAlgo = true;

	else if ((strcmp(type,"standard") == 0) ||
		 (strcmp(type,"-standard") == 0))
	    generalizedAlgo = false;

	else if ((strcmp(type,"-findLargest") == 0))
	    findSmallest = false;

	else if ((strcmp(type,"genBandArpack") == 0) ||
		 (strcmp(type,"-genBandArpack") == 0) ||
		 (strcmp(type,"genBandArpackEigen") == 0) ||
		 (strcmp(type,"-genBandArpackEigen") == 0))
	    typeSolver = EigenSOE_TAGS_ArpackSOE;

	else if ((strcmp(type,"symmBandLapack") == 0) ||
		 (strcmp(type,"-symmBandLapack") == 0) ||
		 (strcmp(type,"symmBandLapackEigen") == 0) ||
		 (strcmp(type,"-symmBandLapackEigen") == 0))
	    typeSolver = EigenSOE_TAGS_SymBandEigenSOE;

	else if ((strcmp(type,"symmGenLapack") == 0) ||
		 (strcmp(type,"-symmGenLapack") == 0) ||
		 (strcmp(type,"symmGenLapackEigen") == 0) ||
		 (strcmp(type,"-symmGenLapackEigen") == 0))
	    typeSolver = EigenSOE_TAGS_SymmGeneralizedEigenSOE;	

    else if ((strcmp(type, "fullGenLapack") == 0) ||
                (strcmp(type, "-fullGenLapack") == 0) ||
                (strcmp(type, "fullGenLapackEigen") == 0) ||
                (strcmp(type, "-fullGenLapackEigen") == 0)) {
	    if (!warning_displayed) {
            opserr << "WARNING - the 'fullGenLapack' eigen solver is VERY SLOW. Consider using the default eigen solver.";
            warning_displayed = true;
		}
        typeSolver = EigenSOE_TAGS_FullGenEigenSOE;
    }

    else if ((strcmp(type,"-feast") == 0) || (strcmp(type,"feast") == 0)) {
        // Ladruno ADR43: band-targeted FEAST — its own argument flow
        // (a frequency band instead of a mode count)
        return OPS_eigenFeast();
    }

#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
    else if ((strcmp(type, "-ladrunoCMS") == 0) ||
             (strcmp(type, "ladrunoCMS") == 0)) {
        return OPS_eigenLadrunoCMS();
    }
#endif

    else if (strcmp(type,"PythonSparse") == 0) {
        pythonSparseEigen = true;
        typeSolver = EigenSOE_TAGS_SparsePythonCompressedEigenSOE;
        // will be updated to the actual type of the eigen solver
        // after the EigenSOE is created
        break;

    } else {
        opserr << "eigen - unknown option specified " << type
                << endln;
    }
    }

    // check argv[loc] for number of modes
    int numEigen;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &numEigen) < 0) {
	opserr << "WARNING eigen numModes?  - can't read numModes\n";
	return -1;
    }

    if (numEigen < 1) {
	opserr << "WARNING eigen numModes?  - illegal numModes: " << numEigen << "\n";
	return -1;
    }
    cmds->setNumEigen(numEigen);

    if (pythonSparseEigen) {
        void *eigenSOEPtr = OPS_SparsePythonEigenSolver();
        if (eigenSOEPtr == 0) {
            return -1;
        }
        providedEigenSOE = static_cast<EigenSOE *>(eigenSOEPtr);
        typeSolver = providedEigenSOE->getClassTag();
    }

    // set eigen soe
    if (cmds->eigen(typeSolver,shift,generalizedAlgo,findSmallest, providedEigenSOE) < 0) {
	opserr<<"WANRING failed to do eigen analysis\n";
	return -1;
    }


    return 0;
}

int OPS_resetModel()
{
    if (cmds == 0) return 0;
    Domain* theDomain = OPS_GetDomain();
    if (theDomain != 0) {
	theDomain->revertToStart();
    }
    TransientIntegrator* theTransientIntegrator = cmds->getTransientIntegrator();
    if (theTransientIntegrator != 0) {
	theTransientIntegrator->revertToStart();
    }

    return 0;
}

int OPS_initializeAnalysis()
{
    if (cmds == 0) return 0;
    DirectIntegrationAnalysis* theTransientAnalysis =
	cmds->getTransientAnalysis();
	VariableTimeStepDirectIntegrationAnalysis* theVariableTimeStepTransientAnalysis =
	cmds->getVariableAnalysis();

    StaticAnalysis* theStaticAnalysis =
	cmds->getStaticAnalysis();

    if (theTransientAnalysis != 0) {
	theTransientAnalysis->initialize();
    }else if (theStaticAnalysis != 0) {
	theStaticAnalysis->initialize();
    }

    Domain* theDomain = OPS_GetDomain();
    if (theDomain != 0) {
	theDomain->initialize();
    }

    return 0;
}

int OPS_printA()
{
    if (cmds == 0) return 0;
    FileStream outputFile;
    OPS_Stream *output = &opserr;

    bool ret = false;
    bool fileSparse = false;
    int baseIndex = 0;
    int precision = 6;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* flag = OPS_GetString();
        if ((strcmp(flag,"file") == 0) || (strcmp(flag,"-file") == 0)) {
            const char* filename = OPS_GetString();
            if (strcmp(filename, "Invalid String Input!") == 0) {
                opserr << "WARNING: printA - filename is not a valid string\n";
                return -1;
            }
            if (outputFile.setFile(filename) != 0) {
                opserr << "printA <filename> .. - failed to open file: " << filename << endln;
                return -1;
            }
            output = &outputFile;
        } else if((strcmp(flag,"ret") == 0) || (strcmp(flag,"-ret") == 0)) {
            ret = true;
        } else if ((strcmp(flag,"sparse") == 0) || (strcmp(flag,"-sparse") == 0)) {
            fileSparse = true;
            // Ladruno: `<baseIndex>` is OPTIONAL (hence the remaining-args guard),
            // but the read was unconditional -- so `printA -sparse -ret`, the
            // natural way to ask for a sparse matrix BACK, consumed `-ret` as the
            // base index, failed to parse it, and returned -1 with
            // "failed to read -sparse <baseIndex>". The working order was the
            // non-obvious `printA -ret -sparse 0`. PEEK first and only consume a
            // token that is not the next option flag.
            //
            // Classification rule and its one caveat are the contact parser's
            // (ladrunoCountLeadingNumbers, OpenSeesOutputCommands.cpp): a token is
            // a FLAG only when '-' is followed by a LETTER, so a NEGATIVE NUMBER is
            // never mistaken for one. OPS_GetString() never returns null -- it hands
            // back the literal "Invalid String Input!" both for a non-string
            // (a Python int argument) and at end of input -- which is not
            // '-'-prefixed and so classifies as a number here; that is the right
            // answer for a numeric argument, and end-of-input cannot reach this
            // branch because the remaining-args guard already excluded it.
            if (OPS_GetNumRemainingInputArgs() > 0) {
                const char *nxt = OPS_GetString();
                bool nextIsFlag = (nxt != 0 && nxt[0] == '-' &&
                                   ((nxt[1] >= 'a' && nxt[1] <= 'z') ||
                                    (nxt[1] >= 'A' && nxt[1] <= 'Z')));
                OPS_ResetCurrentInputArg(-1);          // un-read the peeked token
                if (!nextIsFlag) {
                    int numdata = 1;
                    if (OPS_GetIntInput(&numdata, &baseIndex) < 0) {
                        opserr << "WARNING: printA - failed to read -sparse <baseIndex>\n";
                        return -1;
                    }
                }
            }
        } else if ((strcmp(flag,"precision") == 0) || (strcmp(flag,"-precision") == 0)) {
            if (OPS_GetNumRemainingInputArgs() > 0) {
                int numdata = 1;
                if ((OPS_GetIntInput(&numdata, &precision) < 0) || (precision < 0) || (precision > 16)) {
                    opserr << "WARNING: printA - failed to read precision\n";
                    return -1;
                }
            }
        } else {
            opserr << "WARNING: printA - unknown flag: " << flag << endln;
            return -1;
        }
    }

    LinearSOE* theSOE = cmds->getSOE();
    StaticIntegrator* theStaticIntegrator = cmds->getStaticIntegrator();
    TransientIntegrator* theTransientIntegrator = cmds->getTransientIntegrator();

    if (theSOE != 0) {
        output->setPrecision(precision);
        if (theStaticIntegrator != 0) {
            theStaticIntegrator->formTangent();
        } else if (theTransientIntegrator != 0) {
            theTransientIntegrator->formTangent(0);
        }

        PFEMLinSOE* pfemsoe = dynamic_cast<PFEMLinSOE*>(theSOE);
        if (pfemsoe != 0) {
            pfemsoe->saveK(*output);
            outputFile.close();
            return 0;
        }

        if (fileSparse) {
            if (!ret) {
                // Write Matrix Market header
                const char* mm_comment = (output == &opserr) ? "%%" : "%";

                if (baseIndex == 1) {
                    *output << mm_comment << mm_comment << "MatrixMarket matrix coordinate real general\n";
                } else {
                    *output << mm_comment << mm_comment << "Sparse matrix in COO format\n";
                }
                *output << mm_comment << " First non-commented line contains the number of rows, columns, and non-zero elements\n";
                *output << mm_comment << " The remaining lines contain the indices and values of the non-zero elements\n";
                *output << mm_comment << " Indices are " << baseIndex << "-based\n";
                *output << mm_comment << " (i.e. A(" << baseIndex << "," << baseIndex << ") is the first element)\n";
                int result = theSOE->saveSparseA(*output, baseIndex);
                outputFile.close();
                if (result != 0) {
                    opserr << "WARNING: printA -sparse failed to save sparse matrix" << endln;
                    opserr << "The selected system type may not support sparse matrix output" << endln;
                    return -1;
                }
                // Return 0 to indicate success
                int numdata = 1;
                if (OPS_SetIntOutput(&numdata, &result, true) < 0) {
                    opserr << "WARNING: printA - failed to set output\n";
                    return -1;
                }
                return result;
            } else {
                // Support sparse matrix with -ret flag using GenericDict
                std::vector<int> rowIndices, colIndices;
                std::vector<double> values;
                int result = theSOE->getSparseA(rowIndices, colIndices, values, baseIndex);
                if (result != 0) {
                    opserr << "WARNING: printA -sparse -ret failed to get sparse matrix data" << endln;
                    opserr << "The selected system type may not support sparse matrix output" << endln;
                    return -1;
                }
                
                // Build generic dictionary and return
                GenericDict dict;
                dict["rowIndices"] = rowIndices;
                dict["colIndices"] = colIndices;
                dict["values"] = values;
                
                if (OPS_SetGenericDict(dict) < 0) {
                    opserr << "WARNING: printA -sparse -ret failed to set output" << endln;
                    return -1;
                }
                return 0;
            }
        }

        Matrix *A = const_cast<Matrix*>(theSOE->getA());
        if (A != 0) {
            if (ret) {
                int size = A->noRows() * A->noCols();
                if (size >0) {
                    double& ptr = (*A)(0,0);
                    if (OPS_SetDoubleOutput(&size, &ptr, false) < 0) {
                        opserr << "WARNING: printA - failed to set output\n";
                        return -1;
                    }
                }
            } else {
                *output << *A;
            }
        } else {
            int size = 0;
            double *ptr = 0;
            if (OPS_SetDoubleOutput(&size, ptr, false) < 0) {
                opserr << "WARNING: printA - failed to set output\n";
                return -1;
            }
        }
    } else {
        int size = 0;
        double *ptr = 0;
        if (OPS_SetDoubleOutput(&size, ptr, false) < 0) {
            opserr << "WARNING: printA - failed to set output\n";
            return -1;
        }
    }

    // close the output file
    outputFile.close();
    
    // Return 0 to indicate success when not using -ret flag
    if (!ret) {
        int result = 0;
        int numdata = 1;
        if (OPS_SetIntOutput(&numdata, &result, true) < 0) {
            opserr << "WARNING: printA - failed to set output\n";
            return -1;
        }
    }

    return 0;
}

int OPS_printB()
{
    if (cmds == 0) return 0;
    FileStream outputFile;
    OPS_Stream *output = &opserr;

    LinearSOE* theSOE = cmds->getSOE();
    StaticIntegrator* theStaticIntegrator = cmds->getStaticIntegrator();
    TransientIntegrator* theTransientIntegrator = cmds->getTransientIntegrator();

    bool ret = false;
    if (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if ((strcmp(flag,"file") == 0) || (strcmp(flag,"-file") == 0)) {
	    const char* filename = OPS_GetString();

	    if (outputFile.setFile(filename) != 0) {
		opserr << "printB <filename> .. - failed to open file: " << filename << endln;
		return -1;
	    }
	    output = &outputFile;
	} else if((strcmp(flag,"ret") == 0) || (strcmp(flag,"-ret") == 0)) {
	    ret = true;
	}
    }
    if (theSOE != 0) {
	if (theStaticIntegrator != 0) {
	    theStaticIntegrator->formUnbalance();
	} else if (theTransientIntegrator != 0) {
	    theTransientIntegrator->formUnbalance();
	}

	Vector &b = const_cast<Vector&>(theSOE->getB());
	if (ret) {
	    int size = b.Size();
	    if (size > 0) {
		double &ptr = b(0);
		if (OPS_SetDoubleOutput(&size, &ptr, false) < 0) {
		    opserr << "WARNING: printB - failed to set output\n";
		    return -1;
		}
	    } else {
            size = 0;
            double *ptr2 = 0;
            if (OPS_SetDoubleOutput(&size, ptr2, false) < 0) {
                opserr << "WARNING: printB - failed to set output\n";
                return -1;
            }
	    }
	} else {
	    *output << b;
	}
    } else {
        int size = 0;
        double *ptr = 0;
        if (OPS_SetDoubleOutput(&size, ptr, false) < 0) {
            opserr << "WARNING: printB - failed to set output\n";
            return -1;
        }
    }

    // close the output file
    outputFile.close();

    return 0;
}

// Ladruno (ADR-52 W1-I1b): ladrunoTrialResidualNorm <loadTime> -> the inf-norm (max |component|)
// of the free-DOF dynamic unbalance assembled at the CURRENT nodal TRIAL state. It supplies the
// one primitive OpenSeesPy lacks for an accuracy gate: setNodeDisp/Vel/Accel set the node trial
// vectors but trigger NO element->update(), so reactions()/printB() report a residual that
// ignores the displacement-dependent internal force (measured: |b| stayed 0 at an injected
// state). This helper calls Domain::update() (the same element-state refresh a Newton iteration
// performs) THEN the active integrator's formUnbalance() -> the SOE b is P - getResistingForce-
// IncInertia over the free DOFs, using the node TRIAL disp/vel/accel for ALL terms (internal
// force via update(), inertia M*a and damping C*v via the node trial accel/vel).
//   Optional <loadTime>: the external load is otherwise evaluated at the domain's CURRENT time
// (the just-committed t_{n+1}), but the half-increment residual wants the load at the step
// MIDPOINT. If given, the loads are re-applied at loadTime (applyLoad) around the assembly and
// restored to the committed time after -- faithful for time-varying (dynamic/seismic) loads.
//   ops_Dt: applyLoad(loadTime) sets the global ops_Dt = loadTime - committedTime, which is
// NEGATIVE here (the step has committed, so committedTime = t_{n+1} > loadTime = t_{n+1/2}).
// Rate-dependent materials (Maxwell/ViscousDamper/creep/TDConcrete/...) read ops_Dt inside
// update(), so a negative value would corrupt their trial force (e.g. exp(-ops_Dt/tR) -> a
// GROWING exponential). We therefore drive the element update ourselves with a POSITIVE
// half-step span |committedTime - loadTime| (= dt/2) and restore ops_Dt afterwards.
//   FIDELITY: the residual is EXACT for rate- and path-INDEPENDENT (elastic) materials. For
// rate- or path-DEPENDENT (inelastic/viscous) materials it is APPROXIMATE -- it is evaluated
// AFTER the step commits, so the element reference (committed) state is t_{n+1}, not t_n, and a
// representative positive dt is imposed. Treat the gate as a heuristic accuracy indicator there.
//   The Python half-increment-residual gate injects the interpolated half-step state, reads this
// at the midpoint time, then restores the trial state. READ-ONLY: no commitState, committed
// history is untouched (the next analyze step's newStep overwrites the trial state regardless).
int OPS_LadrunoTrialResidualNorm()
{
    if (cmds == 0) return -1;

    double loadTime = 0.0;
    bool reapplyLoad = false;
    if (OPS_GetNumRemainingInputArgs() > 0) {
        int one = 1;
        if (OPS_GetDoubleInput(&one, &loadTime) < 0) {
            opserr << "WARNING ladrunoTrialResidualNorm - could not read loadTime\n";
            return -1;
        }
        reapplyLoad = true;
    }

    LinearSOE *theSOE = cmds->getSOE();
    Domain *theDomain = cmds->getDomain();
    // Select the integrator from the ACTIVE analysis, not a possibly-stale integrator pointer
    // (an `analysis Static` after a transient run does NOT null theTransientIntegrator, so
    // dispatching on the raw pointer could wrongly add inertia/damping in a static query).
    TransientIntegrator *theTransientIntegrator =
        (cmds->getTransientAnalysis() != 0) ? cmds->getTransientIntegrator() : 0;
    StaticIntegrator *theStaticIntegrator =
        (theTransientIntegrator == 0 && cmds->getStaticAnalysis() != 0) ? cmds->getStaticIntegrator() : 0;
    if (theTransientIntegrator == 0 && theStaticIntegrator == 0) {   // defensive fallback
        theTransientIntegrator = cmds->getTransientIntegrator();
        if (theTransientIntegrator == 0) theStaticIntegrator = cmds->getStaticIntegrator();
    }

    double normVal = 0.0;
    if (theSOE != 0 && theDomain != 0 &&
        (theStaticIntegrator != 0 || theTransientIntegrator != 0)) {
        double committedTime = theDomain->getCurrentTime();
        double savedOpsDt = ops_Dt;
        // evaluate the external load at the requested (midpoint) time
        if (reapplyLoad)
            theDomain->applyLoad(loadTime);
        // refresh element/material TRIAL state to the injected node trial -- mirrors
        // Domain::update() but forces a non-negative ops_Dt (see header note) so rate-dependent
        // materials see a physical positive time increment, not the negative loadTime - t_{n+1}.
        double trialDt = reapplyLoad ? (committedTime - loadTime) : savedOpsDt;
        if (trialDt < 0.0) trialDt = -trialDt;
        ops_Dt = trialDt;
        ops_TheActiveDomain = theDomain;
        ElementIter &theEles = theDomain->getElements();
        Element *theEle;
        while ((theEle = theEles()) != 0) {
            ops_TheActiveElement = theEle;
            theEle->update();
        }
        // assemble the free-DOF unbalance into the SOE b vector.
        if (theTransientIntegrator != 0)
            theTransientIntegrator->formUnbalance();
        else
            theStaticIntegrator->formUnbalance();
        const Vector &b = theSOE->getB();
        int n = b.Size();
        for (int i = 0; i < n; i++) {
            double v = b(i);
            if (v < 0.0) v = -v;
            if (v > normVal) normVal = v;
        }
        // restore the external load + ops_Dt to the committed step (the next step re-applies)
        if (reapplyLoad)
            theDomain->applyLoad(committedTime);
        ops_Dt = savedOpsDt;
    }

    int one = 1;
    if (OPS_SetDoubleOutput(&one, &normVal, true) < 0) {
        opserr << "WARNING ladrunoTrialResidualNorm - failed to set output\n";
        return -1;
    }
    return 0;
}

int OPS_printX()
{
    if (cmds == 0) return 0;
    FileStream outputFile;
    OPS_Stream *output = &opserr;

    LinearSOE* theSOE = cmds->getSOE();
    //StaticIntegrator* theStaticIntegrator = cmds->getStaticIntegrator();
    //TransientIntegrator* theTransientIntegrator = cmds->getTransientIntegrator();

    bool ret = false;
    if (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if ((strcmp(flag,"file") == 0) || (strcmp(flag,"-file") == 0)) {
	    const char* filename = OPS_GetString();

	    if (outputFile.setFile(filename) != 0) {
		opserr << "printX <filename> .. - failed to open file: " << filename << endln;
		return -1;
	    }
	    output = &outputFile;
	} else if((strcmp(flag,"ret") == 0) || (strcmp(flag,"-ret") == 0)) {
	    ret = true;
	}
    }
    if (theSOE != 0) {
      /*
	if (theStaticIntegrator != 0) {
	  theStaticIntegrator->formUnbalance();
	} else if (theTransientIntegrator != 0) {
	  theTransientIntegrator->formUnbalance();
	}
      */
	Vector &x = const_cast<Vector&>(theSOE->getX());
	if (ret) {
	    int size = x.Size();
	    if (size > 0) {
		double &ptr = x(0);
		if (OPS_SetDoubleOutput(&size, &ptr, false) < 0) {
		    opserr << "WARNING: printX - failed to set output\n";
		    return -1;
		}
	    } else {
            size = 0;
            double *ptr2 = 0;
            if (OPS_SetDoubleOutput(&size, ptr2, false) < 0) {
                opserr << "WARNING: printX - failed to set output\n";
                return -1;
            }
	    }
	} else {
	    *output << x;
	}
    } else {
        int size = 0;
        double *ptr = 0;
        if (OPS_SetDoubleOutput(&size, ptr, false) < 0) {
            opserr << "WARNING: printX - failed to set output\n";
            return -1;
        }
    }

    // close the output file
    outputFile.close();

    return 0;
}

int printNode(OPS_Stream& output);
int printElement(OPS_Stream& output);
int printAlgorithm(OPS_Stream& output);
int printIntegrator(OPS_Stream& output);

int OPS_printModel()
{
    int res = 0;

    int flag = OPS_PRINT_CURRENTSTATE;

    FileStream outputFile;
    OPS_Stream *output = &opserr;
    bool done = false;

    Domain* theDomain = OPS_GetDomain();
    if (theDomain == 0) return -1;

    // if just 'print' then print out the entire domain
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << *theDomain;
        return 0;
    }

    while (done == false && OPS_GetNumRemainingInputArgs() > 0) {

        const char* arg = OPS_GetString();

        // if 'print ele i j k..' print out some elements
        if ((strcmp(arg, "-ele") == 0) || (strcmp(arg, "ele") == 0)) {
            res = printElement(*output);
            done = true;
        }
        // if 'print node i j k ..' print out some nodes
        else if ((strcmp(arg, "-node") == 0) || (strcmp(arg, "node") == 0)) {
            res = printNode(*output);
            done = true;
        }

        // if 'print integrator flag' print out the integrator
        else if ((strcmp(arg, "integrator") == 0) || (strcmp(arg, "-integrator") == 0)) {
            res = printIntegrator(*output);
            done = true;
        }

        // if 'print algorithm flag' print out the algorithm
        else if ((strcmp(arg, "algorithm") == 0) || (strcmp(arg, "-algorithm") == 0)) {
            res = printAlgorithm(*output);
            done = true;
        }

        // if 'print -JSON' print using JSON format
        else if ((strcmp(arg, "JSON") == 0) || (strcmp(arg, "-JSON") == 0)) {
            flag = OPS_PRINT_PRINTMODEL_JSON;
        }

        else {

            if ((strcmp(arg, "file") == 0) || (strcmp(arg, "-file") == 0)) {}

            if (OPS_GetNumRemainingInputArgs() < 1) break;
            const char* filename = OPS_GetString();

            openMode mode = APPEND;
            if (flag == OPS_PRINT_PRINTMODEL_JSON)
                mode = OVERWRITE;
            if (outputFile.setFile(filename, mode) != 0) {
                opserr << "print <filename> .. - failed to open file: " << filename << endln;
                return -1;
            }

            SimulationInformation* simulationInfo = cmds->getSimulationInformation();
            if (simulationInfo == 0) return -1;

            // if just 'print <filename>' then print out the entire domain to eof
            if (OPS_GetNumRemainingInputArgs() < 1) {
                if (flag == OPS_PRINT_PRINTMODEL_JSON)
                    simulationInfo->Print(outputFile, flag);
                theDomain->Print(outputFile, flag);
                return 0;
            }

            output = &outputFile;

        }
    }

    // close the output file
    outputFile.close();
    return res;
}

void* OPS_KrylovNewton()
{
    if (cmds == 0) return 0;
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    LadrunoFactorReuseOptions reuseOpts;   // Ladruno WP-188
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag,"-iterate") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		iterateTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		iterateTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		iterateTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-increment") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		incrementTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		incrementTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		incrementTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-maxDim") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    maxDim = atoi(flag);
	    int numdata = 1;
	    if (OPS_GetIntInput(&numdata, &maxDim) < 0) {
		opserr<< "WARNING KrylovNewton failed to read maxDim\n";
		return 0;
	    }
	} else if (LadrunoFactorReuse::parseOPS(flag, reuseOpts) < 0) {  // Ladruno WP-188
	    return 0;
	}
    }
    if (!reuseOpts.consistent())   // Ladruno WP-188
      return 0;

    ConvergenceTest* theTest = cmds->getCTest();
    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return 0;
    }

    Accelerator *theAccel;
    theAccel = new KrylovAccelerator(maxDim, iterateTangent);

    AcceleratedNewton *theAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
    if (reuseOpts.maxSteps > 0)   // Ladruno WP-188
      theAlgo->setFactorReuse(reuseOpts);
    return theAlgo;
}

void* OPS_RaphsonNewton()
{
    if (cmds == 0) return 0;
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;

    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag,"-iterate") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		iterateTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		iterateTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		iterateTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-increment") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		incrementTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		incrementTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		incrementTangent = NO_TANGENT;
	    }
	}
    }

    ConvergenceTest* theTest = cmds->getCTest();
    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return 0;
    }

    Accelerator *theAccel;
    theAccel = new RaphsonAccelerator(iterateTangent);

    return new AcceleratedNewton(*theTest, theAccel, incrementTangent);
}

void* OPS_MillerNewton()
{
    if (cmds == 0) return 0;
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag,"-iterate") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		iterateTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		iterateTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		iterateTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-increment") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		incrementTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		incrementTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		incrementTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-maxDim") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    maxDim = atoi(flag);
	    int numdata = 1;
	    if (OPS_GetIntInput(&numdata, &maxDim) < 0) {
		opserr<< "WARNING KrylovNewton failed to read maxDim\n";
		return 0;
	    }
	}
    }

    ConvergenceTest* theTest = cmds->getCTest();
    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return 0;
    }

    Accelerator *theAccel = 0;
    return new AcceleratedNewton(*theTest, theAccel, incrementTangent);
}

void* OPS_SecantNewton()
{
    if (cmds == 0) return 0;
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    int numTerms = 2;
    bool cutOut = false;
    double R[2];
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag,"-iterate") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		iterateTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		iterateTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		iterateTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-increment") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		incrementTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		incrementTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		incrementTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-maxDim") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    int numdata = 1;
	    if (OPS_GetIntInput(&numdata, &maxDim) < 0) {
		opserr<< "WARNING SecantNewton failed to read maxDim\n";
		return 0;
	    }
	} else if (strcmp(flag,"-numTerms") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    int numdata = 1;
	    if (OPS_GetIntInput(&numdata, &numTerms) < 0) {
		opserr<< "WARNING SecantNewton failed to read maxDim\n";
		return 0;
	    }
	} else if ((strcmp(flag,"-cutOut") == 0 || strcmp(flag,"-cutout") == 0)
		   && OPS_GetNumRemainingInputArgs() > 1) {
	  int numdata = 2;
	  if (OPS_GetDoubleInput(&numdata, R) < 0) {
	    opserr << "WARNING SecantNewton failed to read cutOut values R1 and R2" << endln;
	    return 0;
	  }
	  cutOut = true;
	}
    }

    ConvergenceTest* theTest = cmds->getCTest();
    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return 0;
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

    return new AcceleratedNewton(*theTest, theAccel, incrementTangent);
}

void* OPS_PeriodicNewton()
{
    if (cmds == 0) return 0;
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag,"-iterate") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		iterateTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		iterateTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		iterateTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-increment") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2,"current") == 0) {
		incrementTangent = CURRENT_TANGENT;
	    }
	    if (strcmp(flag2,"initial") == 0) {
		incrementTangent = INITIAL_TANGENT;
	    }
	    if (strcmp(flag2,"noTangent") == 0) {
		incrementTangent = NO_TANGENT;
	    }
	} else if (strcmp(flag,"-maxDim") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    maxDim = atoi(flag);
	    int numdata = 1;
	    if (OPS_GetIntInput(&numdata, &maxDim) < 0) {
		opserr<< "WARNING KrylovNewton failed to read maxDim\n";
		return 0;
	    }
	}
    }

    ConvergenceTest* theTest = cmds->getCTest();
    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return 0;
    }

    Accelerator *theAccel;
    theAccel = new PeriodicAccelerator(maxDim, iterateTangent);

    return new AcceleratedNewton(*theTest, theAccel, incrementTangent);
}

void* OPS_NewtonLineSearch()
{
    if (cmds == 0) return 0;
    ConvergenceTest* theTest = cmds->getCTest();

    if (theTest == 0) {
	opserr << "ERROR: No ConvergenceTest yet specified\n";
	return 0;
    }

    // set some default variable
    double tol        = 0.8;
    int    maxIter    = 10;
    double maxEta     = 10.0;
    double minEta     = 0.1;
    int    pFlag      = 1;
    int    typeSearch = 0;

    int numdata = 1;

    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if (strcmp(flag, "-tol") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    if (OPS_GetDoubleInput(&numdata, &tol) < 0) {
		opserr << "WARNING NewtonLineSearch failed to read tol\n";
		return 0;
	    }

	} else if (strcmp(flag, "-maxIter") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    if (OPS_GetIntInput(&numdata, &maxIter) < 0) {
		opserr << "WARNING NewtonLineSearch failed to read maxIter\n";
		return 0;
	    }

	} else if (strcmp(flag, "-pFlag") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    if (OPS_GetIntInput(&numdata, &pFlag) < 0) {
		opserr << "WARNING NewtonLineSearch failed to read pFlag\n";
		return 0;
	    }

	} else if (strcmp(flag, "-minEta") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    if (OPS_GetDoubleInput(&numdata, &minEta) < 0) {
		opserr << "WARNING NewtonLineSearch failed to read minEta\n";
		return 0;
	    }

	} else if (strcmp(flag, "-maxEta") == 0 && OPS_GetNumRemainingInputArgs()>0) {

	    if (OPS_GetDoubleInput(&numdata, &maxEta) < 0) {
		opserr << "WARNING NewtonLineSearch failed to read maxEta\n";
		return 0;
	    }

	} else if (strcmp(flag, "-type") == 0 && OPS_GetNumRemainingInputArgs()>0) {
	    const char* flag2 = OPS_GetString();

	    if (strcmp(flag2, "Bisection") == 0)
		typeSearch = 1;
	    else if (strcmp(flag2, "Secant") == 0)
		typeSearch = 2;
	    else if (strcmp(flag2, "RegulaFalsi") == 0)
		typeSearch = 3;
	    else if (strcmp(flag2, "LinearInterpolated") == 0)
		typeSearch = 3;
	    else if (strcmp(flag2, "InitialInterpolated") == 0)
		typeSearch = 0;
	}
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

    return new NewtonLineSearch(*theTest, theLineSearch);
}

int OPS_getCTestNorms()
{
    if (cmds == 0) return 0;
    ConvergenceTest* theTest = cmds->getCTest();

    if (theTest != 0) {
	const Vector &norms = theTest->getNorms();
	int numdata = norms.Size();
	double* data = new double[numdata];

	for (int i=0; i<numdata; i++) {
	    data[i] = norms(i);
	}

	if (OPS_SetDoubleOutput(&numdata, data, false) < 0) {
	    opserr << "WARNING failed to set test norms\n";
	    delete [] data;
	    return -1;
	}
	delete [] data;
	return 0;
    }

    opserr << "ERROR testNorms - no convergence test!\n";
    return -1;
}

int OPS_getCTestIter()
{
    if (cmds == 0) return 0;
    ConvergenceTest* theTest = cmds->getCTest();

    if (theTest != 0) {
	int res = theTest->getNumTests();
	int numdata = 1;
	if (OPS_SetIntOutput(&numdata, &res, true) < 0) {
	    opserr << "WARNING failed to set test iter\n";
	    return -1;
	}

	return 0;
    }

    opserr << "ERROR testIter - no convergence test!\n";
    return -1;
}

// Ladruno (ADR-80 S1): runtime control of the active LadrunoLoadControl.
// WHY THIS EXISTS. `integrator LadrunoLoadControl ...` CONSTRUCTS A NEW OBJECT,
// so a caller-driven adaptive ladder that re-issues it every step destroys the
// predictor state and the predictor never fires -- measured, not theorised
// (80c: frac=1 was byte-identical to frac=0 under that idiom). Resize the step
// through this command instead and the object, and its prediction, survive:
//   ok = analyze(1)
//   while ok != 0:
//       ladrunoLoadControl('setDeltaLambda', dl*0.5);  ok = analyze(1)
// Subcommands: setDeltaLambda v | deltaLambda | extrapolate | armed
// With no subcommand returns deltaLambda.
int OPS_LadrunoLoadControlCmd()
{
    if (cmds == 0) return 0;
    StaticIntegrator *si = cmds->getStaticIntegrator();
    if (si == 0 || si->getClassTag() != INTEGRATOR_TAGS_LadrunoLoadControl) {
        opserr << "WARNING ladrunoLoadControl - the active static integrator is not a LadrunoLoadControl (set `integrator LadrunoLoadControl ...` first)\n";
        return -1;
    }
    LadrunoLoadControl *lc = (LadrunoLoadControl *)si;

    double out;
    int numData = 1;

    if (OPS_GetNumRemainingInputArgs() < 1) {
        out = lc->getDeltaLambda();
        if (OPS_SetDoubleOutput(&numData, &out, true) < 0) return -1;
        return 0;
    }

    const char *sub = OPS_GetString();

    if (strcmp(sub, "setDeltaLambda") == 0) {
        if (OPS_GetNumRemainingInputArgs() < 1) {
            opserr << "WARNING ladrunoLoadControl setDeltaLambda - needs a value\n";
            return -1;
        }
        double v;
        if (OPS_GetDoubleInput(&numData, &v) < 0) {
            opserr << "WARNING ladrunoLoadControl setDeltaLambda - bad value\n";
            return -1;
        }
        lc->setDeltaLambda(v);
        out = lc->getDeltaLambda();
        if (OPS_SetDoubleOutput(&numData, &out, true) < 0) return -1;
        return 0;
    }

    if (strcmp(sub, "deltaLambda") == 0)      out = lc->getDeltaLambda();
    else if (strcmp(sub, "extrapolate") == 0) out = lc->getExtrapolate();
    else if (strcmp(sub, "armed") == 0)       out = lc->predictorArmed() ? 1.0 : 0.0;
    // Ladruno (ADR-80 P3): the tangent route is STATELESS, so `armed` is
    // meaningless for it. `tangentPredicts` is the honest analogue -- how many
    // increments actually took the b -= K*du_D path.
    else if (strcmp(sub, "tangentPredictor") == 0) out = lc->getTangentPredictor() ? 1.0 : 0.0;
    else if (strcmp(sub, "tangentPredicts") == 0)  out = (double)lc->getTangentPredictCount();
    else {
        opserr << "WARNING ladrunoLoadControl - unknown subcommand (want setDeltaLambda|deltaLambda|extrapolate|armed|tangentPredictor|tangentPredicts)\n";
        return -1;
    }
    if (OPS_SetDoubleOutput(&numData, &out, true) < 0) return -1;
    return 0;
}

// Ladruno: the two solver-state runtime commands. The SUBCOMMAND DISPATCH now
// lives in SRC/analysis/integrator/LadrunoSolverQuery.h so the classic Tcl engine
// (SRC/tcl/commands.cpp) can share it verbatim -- see #729 and that header's note
// for why it had to be header-only and why the integrator is a parameter. What is
// left here is only this engine's half: hand the core the integrator held by the
// `cmds` singleton, which is state ONLY the DL engine has.
int OPS_LadrunoArcLengthCmd()
{
    if (cmds == 0) return 0;
    return Ladruno::arcLengthCommand(cmds->getStaticIntegrator());
}

int OPS_LadrunoDRCmd()
{
    if (cmds == 0) return 0;
    return Ladruno::drCommand(cmds->getTransientIntegrator());
}

// Ladruno WP-221: the half-storage asymmetry guard of the active system; the
// dispatch is shared with classic Tcl (LadrunoSymmetryGuardQuery.h).
int OPS_LadrunoSymmetryGuard()
{
    if (cmds == 0) return 0;
    return Ladruno::symmetryGuardCommand(cmds->getSOE(), cmds->getEigenSOE());
}

// Ladruno WP-296 (ADR-296): element activation that keeps the sparsity; the
// command is shared with classic Tcl (SRC/domain/domain/LadrunoActivation.h).
int OPS_LadrunoActivate()
{
    if (cmds == 0) return 0;
    int result = 0;
    if (Ladruno::activateCommand(cmds->getDomain(), result) < 0)
        return -1;
    int one = 1;
    return OPS_SetIntOutput(&one, &result, true);
}


int OPS_Database()
{
    if (cmds == 0) return 0;
    // make sure at least one other argument to contain integrator
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING need to specify a Database type; valid type File, MySQL, BerkeleyDB \n";
	return -1;
    }

    //
    // check argv[1] for type of Database, parse in rest of arguments
    // needed for the type of Database, create the object and add to Domain
    //

    // a File Database
    const char* type = OPS_GetString();
    if (strcmp(type,"File") == 0) {
	if (OPS_GetNumRemainingInputArgs() < 1) {
	    opserr << "WARNING database File fileName? ";
	    return -1;
	}

	const char* filename = OPS_GetString();
	cmds->setFileDatabase(filename);

	return 0;
    }
    opserr << "WARNING No database type exists ";
    opserr << "for database of type:" << type << "valid database type File\n";

    return -1;
}

int OPS_save()
{
    if (cmds == 0) return 0;
    // make sure at least one other argument to contain type of system
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING save no commit tag - want save commitTag?";
	return -1;
    }

    // check argv[1] for commitTag
    int commitTag;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &commitTag) < 0) {
	opserr << "WARNING - save could not read commitTag " << endln;
	return -1;
    }

    FE_Datastore* theDatabase = cmds->getDatabase();
    if (theDatabase == 0) {
	opserr << "WARNING: save - no database has been constructed\n";
	return -1;
    }

    if (theDatabase->commitState(commitTag) < 0) {
	opserr << "WARNING - database failed to commitState \n";
	return -1;
    }

    return 0;
}

int OPS_restore()
{
    if (cmds == 0) return 0;
    // make sure at least one other argument to contain type of system
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING restore no commit tag - want restore commitTag?";
	return -1;
    }

    // check argv[1] for commitTag
    int commitTag;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &commitTag) < 0) {
	opserr << "WARNING - restore could not read commitTag " << endln;
	return -1;
    }

    FE_Datastore* theDatabase = cmds->getDatabase();
    if (theDatabase == 0) {
	opserr << "WARNING: save - no database has been constructed\n";
	return -1;
    }

    if (theDatabase->restoreState(commitTag) < 0) {
	opserr << "WARNING - database failed to restore state \n";
	return -1;
    }

    return 0;
}

int OPS_startTimer()
{
    if (cmds == 0) return 0;
    Timer* timer = cmds->getTimer();
    if (timer == 0) return -1;
    timer->start();
    return 0;
}

int OPS_stopTimer()
{
    if (cmds == 0) return 0;
    Timer* theTimer = cmds->getTimer();
    if (theTimer == 0) return -1;
    theTimer->pause();
    opserr << *theTimer;
    return 0;
}

// Ladruno stack profiler (P5). Drives the process-global Profiler that the engine
// hot-path OPS_PROFILE_SCOPE seams (P2) accumulate into, and emits the HDF5 the
// Python backend reads. Subcommands:
//   profiler start [-deep] [-memory] [-perStep]   begin a run (coarse always; -deep
//                                                  adds per-element, -memory the
//                                                  alloc counters, -perStep the series)
//   profiler stop                                  end the run
//   profiler reset                                 clear trees/series (config kept)
//   profiler report <filename> [-run <id>]         append run <id> to the HDF5 dataset
//   profiler memory                                -> peak bytes (int)
int OPS_profiler()
{
    if (cmds == 0) return 0;
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING profiler - expected subcommand: start|stop|reset|report|checkpoint|memory\n";
        return -1;
    }
    const char* sub = OPS_GetString();
    ops_profiler::Profiler& P = ops_profiler::theProfiler();

    if (strcmp(sub, "start") == 0) {
        bool deep = false, mem = false;
        while (OPS_GetNumRemainingInputArgs() > 0) {
            const char* opt = OPS_GetString();
            if (strcmp(opt, "-deep") == 0)         deep = true;
            else if (strcmp(opt, "-memory") == 0)  mem = true;
            else if (strcmp(opt, "-perStep") == 0) P.config().perStep = true;
        }
        P.setDeep(deep);
        P.setMem(mem);
        P.start();
        return 0;
    }
    if (strcmp(sub, "stop") == 0)  { P.stop();  return 0; }
    if (strcmp(sub, "reset") == 0) { P.reset(); return 0; }

    if (strcmp(sub, "report") == 0) {
        if (OPS_GetNumRemainingInputArgs() < 1) {
            opserr << "WARNING profiler report <filename> [-run <id>]\n";
            return -1;
        }
        const char* fname = OPS_GetString();
        const char* runid = "run0";
        while (OPS_GetNumRemainingInputArgs() > 0) {
            const char* opt = OPS_GetString();
            if (strcmp(opt, "-run") == 0 && OPS_GetNumRemainingInputArgs() > 0)
                runid = OPS_GetString();
        }
        const ops_profiler::ProfileNode& rollup = P.mergedRollup();
        ops_profiler::RunMeta meta = P.buildMeta();
        LinearSOE* theSOE = cmds->getSOE();                 // P0#2: nDOF normalizer
        if (theSOE != 0) meta.nDOF = theSOE->getNumEqn();
        ops_profiler_fillModelMeta(meta, cmds->getDomain());   // Ladruno ADR-75 P1i

        // Ladruno: populate the run-header identity (algorithm / integrator /
        // solver names) + the explicit-dynamics dt_cr lever (P0#5). The names are
        // the type strings the user typed, captured at command time (getClassType()
        // returns "UnknownMovableObject" for these analysis classes), so a diff is
        // interpretable. dt_cr drives the "could raise dt" oversample badge.
        meta.algorithm  = cmds->getAlgorithmName();
        meta.solver     = cmds->getSolverName();
        meta.integrator = cmds->getIntegratorName();
        // getCriticalTimeStep() is virtual (base returns -1.0); the explicit
        // integrators (CentralDifferenceLadruno / ExplicitBatheLNVD) override it.
        // Left 0 when no transient integrator reports one (implicit / static runs).
        TransientIntegrator* theTI = cmds->getTransientIntegrator();
        if (theTI != 0) {
            const double dtcr = theTI->getCriticalTimeStep();
            if (dtcr > 0.0) {
                meta.dt_cr = dtcr;
                // oversample = dt_cr / dt: >1 means the step is finer than critical.
                // dt_max comes from the per-step series (buildMeta); 0 without -perStep.
                if (meta.dt_max > 0.0)
                    meta.oversample_ratio = dtcr / meta.dt_max;
            }
        }

        ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
        const ops_profiler::Series& ser = P.series();

        ops_profiler::ProfilerHDF5Writer w;
        if (!w.open(fname)) {
            opserr << "WARNING profiler report - could not open '" << fname << "'\n";
            return -1;
        }
        bool ok = w.writeRun(runid, rollup, meta,
                             (ser.nSteps() > 0 ? &ser : (const ops_profiler::Series*)0),
                             snap);
        w.close();
        if (!ok) {
            opserr << "WARNING profiler report - writeRun failed (run id '" << runid
                   << "' may already exist in '" << fname << "')\n";
            return -1;
        }
        return 0;
    }

    // Ladruno (ADR-74 pre-G3 hardening): mid-run snapshot; see the classic-Tcl
    // twin in tcl/commands.cpp for the full rationale. Overwrites via tmp+rename.
    if (strcmp(sub, "checkpoint") == 0) {
        if (OPS_GetNumRemainingInputArgs() < 1) {
            opserr << "WARNING profiler checkpoint <filename> [-run <id>]\n";
            return -1;
        }
        const char* fname = OPS_GetString();
        const char* runid = "run0";
        while (OPS_GetNumRemainingInputArgs() > 0) {
            const char* opt = OPS_GetString();
            if (strcmp(opt, "-run") == 0 && OPS_GetNumRemainingInputArgs() > 0)
                runid = OPS_GetString();
        }
        const ops_profiler::ProfileNode& rollup = P.mergedRollup(true);
        ops_profiler::RunMeta meta = P.buildMeta();
        LinearSOE* theSOE = cmds->getSOE();
        if (theSOE != 0) meta.nDOF = theSOE->getNumEqn();
        ops_profiler_fillModelMeta(meta, cmds->getDomain());   // Ladruno ADR-75 P1i
        meta.algorithm  = cmds->getAlgorithmName();
        meta.solver     = cmds->getSolverName();
        meta.integrator = cmds->getIntegratorName();
        TransientIntegrator* theTI = cmds->getTransientIntegrator();
        if (theTI != 0) {
            const double dtcr = theTI->getCriticalTimeStep();
            if (dtcr > 0.0) {
                meta.dt_cr = dtcr;
                if (meta.dt_max > 0.0)
                    meta.oversample_ratio = dtcr / meta.dt_max;
            }
        }
        ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
        const ops_profiler::Series& ser = P.series();

        std::string tmpname = std::string(fname) + ".tmp";
        // Ladruno (ADR-74 review A2): writer appends to an existing file, so a
        // stale .tmp we fail to clear wedges every future checkpoint behind a
        // misleading "writeRun failed". Detect the failed clear, report the cause.
        remove(tmpname.c_str());               // stale tmp from a prior kill
        { FILE* stale = fopen(tmpname.c_str(), "rb");
          if (stale != 0) {
              fclose(stale);
              opserr << "WARNING profiler checkpoint - could not clear stale '"
                     << tmpname.c_str() << "' (locked or permission-denied); skipping "
                     << "this checkpoint so the last good '" << fname << "' is preserved\n";
              return -1;
          }
        }
        ops_profiler::ProfilerHDF5Writer w;
        if (!w.open(tmpname.c_str())) {
            opserr << "WARNING profiler checkpoint - could not open '" << tmpname.c_str() << "'\n";
            return -1;
        }
        bool ok = w.writeRun(runid, rollup, meta,
                             (ser.nSteps() > 0 ? &ser : (const ops_profiler::Series*)0),
                             snap);
        w.close();
        if (!ok) {
            opserr << "WARNING profiler checkpoint - writeRun failed for '" << tmpname.c_str() << "'\n";
            return -1;
        }
        if (rename(tmpname.c_str(), fname) != 0) {        // Windows: no replace-existing
            remove(fname);
            if (rename(tmpname.c_str(), fname) != 0) {
                opserr << "WARNING profiler checkpoint - could not move '" << tmpname.c_str()
                       << "' over '" << fname << "' (snapshot left at the .tmp name)\n";
                return -1;
            }
        }
        return 0;
    }

    if (strcmp(sub, "memory") == 0) {
        ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
        int value   = (int) snap.peak_bytes;                // v1: peak bytes as int
        int numdata = 1;
        if (OPS_SetIntOutput(&numdata, &value, true) < 0) {
            opserr << "WARNING profiler memory - failed to set output\n";
            return -1;
        }
        return 0;
    }

    opserr << "WARNING profiler - unknown subcommand '" << sub << "'\n";
    return -1;
}

// Ladruno (ADR-73 P2): LadrunoStaggeredAnalyze — the iterated fixed-stress driver
// for LadrunoPorousOverlay. TRANSIENT-only. Two forms:
//   LadrunoStaggeredAnalyze $n $dt <-tol $t> <-maxIter $k> <-pScale $s> <-verbose>
//     -> int return (0 / negative, the `analyze` convention)
//   LadrunoStaggeredAnalyze -stats
//     -> {nSteps totalFluidSolves meanIters maxIters lastResidual maxResidual}
//        (last run's telemetry; zeros before any run)
// Ladruno WP-232f: the `mpm` command of the DL engines (Python, DL Tcl). Mode A's
// `mpm analyze` composes the user's analysis, which this engine keeps in the
// `cmds` singleton; classic Tcl has its own bridge in commands.cpp
// (tests/mpm_implicit_interface.md §4, the LadrunoStaggeredAnalyze pattern).
int OPS_LadrunoMPMWithAnalysis(StaticAnalysis *, DirectIntegrationAnalysis *, StaticIntegrator *,
                               TransientIntegrator *, ConstraintHandler *,
                               LinearSOE *, int);   // Ladruno WP-232f; WP-232j: + the SOE
int OPS_LadrunoMPMDL()
{
    if (cmds == 0) return OPS_LadrunoMPMWithAnalysis(0, 0, 0, 0, 0, 0, -1);   // Ladruno WP-232f / 232j
    // Ladruno WP-232j: the system too (mode A refuses a symmetric-storage SOE with
    // `mpm antiLocking fbar`); PARDISO's symmetric modes are known only under _PARDISO.
    int pardisoMatType = -1;   // Ladruno WP-232j
#ifdef _PARDISO
    if (PARDISOGenLinSOE *ps = dynamic_cast<PARDISOGenLinSOE *>(cmds->getSOE()))   // Ladruno WP-232j
        pardisoMatType = ps->getMatType();
#endif
#ifdef _MUMPS
    if (MumpsSOE *ms = dynamic_cast<MumpsSOE *>(cmds->getSOE()))   // Ladruno WP-232j
        pardisoMatType = ms->ladrunoGetMatType();
#endif
    return OPS_LadrunoMPMWithAnalysis(cmds->getStaticAnalysis(), cmds->getTransientAnalysis(),
                                      cmds->getStaticIntegrator(), cmds->getTransientIntegrator(),
                                      cmds->getHandler(), cmds->getSOE(),
                                      pardisoMatType);           // Ladruno WP-232f / 232j
}

int OPS_LadrunoStaggeredAnalyze()
{
    if (cmds == 0) return 0;
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- expected `$n $dt "
                  "<-tol $t> <-maxIter $k> <-pScale $s> <-verbose>` or `-stats`\n";
        return -1;
    }

    // peek the first token (must be OPS_GetStringFromAll — under openseespy a
    // bare-int arg makes OPS_GetString return "Invalid String Input!").
    char firstBuf[64];
    const char* first = OPS_GetStringFromAll(firstBuf, 64);
    if (first == 0) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- could not read the first argument\n";
        return -1;
    }

    // ---- `-stats` form: return the last run's telemetry list -----------------
    if (strcmp(first, "-stats") == 0) {
        const ladruno_overlay::LadrunoStaggeredStats& st =
            ladruno_overlay::LadrunoStaggeredLastStats();
        double out[6];
        out[0] = (double)st.nSteps;
        out[1] = (double)st.totalFluidSolves;
        out[2] = st.meanIters;
        out[3] = (double)st.maxIters;
        out[4] = st.lastResidual;
        out[5] = st.maxResidual;
        int numdata = 6;
        if (OPS_SetDoubleOutput(&numdata, out, false) < 0) {
            opserr << "WARNING LadrunoStaggeredAnalyze -stats -- failed to set output\n";
            return -1;
        }
        return 0;
    }

    // ---- analyze form: the first token was $n; put it back and read it as int --
    OPS_ResetCurrentInputArg(-1);
    int nSteps = 0;
    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &nSteps) < 0) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- invalid numSteps\n";
        return -1;
    }
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- need `$n $dt ...` (dt missing)\n";
        return -1;
    }
    double dt = 0.0;
    if (OPS_GetDoubleInput(&numdata, &dt) < 0) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- invalid dt\n";
        return -1;
    }

    double tol = 1e-6, pScale = 1.0;
    int    maxIter = 500;
    bool   verbose = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetString();
        if (strcmp(opt, "-tol") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1 ||
                OPS_GetDoubleInput(&numdata, &tol) < 0) {
                opserr << "WARNING LadrunoStaggeredAnalyze -tol needs a value\n";
                return -1;
            }
        } else if (strcmp(opt, "-maxIter") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1 ||
                OPS_GetIntInput(&numdata, &maxIter) < 0) {
                opserr << "WARNING LadrunoStaggeredAnalyze -maxIter needs a value\n";
                return -1;
            }
        } else if (strcmp(opt, "-pScale") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1 ||
                OPS_GetDoubleInput(&numdata, &pScale) < 0) {
                opserr << "WARNING LadrunoStaggeredAnalyze -pScale needs a value\n";
                return -1;
            }
        } else if (strcmp(opt, "-verbose") == 0) {
            verbose = true;
        } else {
            opserr << "WARNING LadrunoStaggeredAnalyze -- unknown option '"
                   << opt << "'\n";
            return -1;
        }
    }

    // TRANSIENT-only (⟨A-3⟩): a static analysis is a hard fatal. Mirror
    // OPS_analyze's dispatch — creating a transient analysis nulls the static one.
    if (cmds->getStaticAnalysis() != 0) {
        opserr << "ERROR LadrunoStaggeredAnalyze -- a static analysis is active. "
                  "The driver is TRANSIENT-only: under a static analysis the domain "
                  "\"time\" is the load factor and an iterated dLambda fluid march is "
                  "silently wrong physics (ADR-73 A-3). Build a transient analysis, "
                  "or use -staticMode hold|steady on the overlay.\n";
        return -1;
    }
    DirectIntegrationAnalysis* dia = cmds->getTransientAnalysis();
    if (dia == 0) {
        opserr << "ERROR LadrunoStaggeredAnalyze -- no transient analysis has been "
                  "constructed (need `analysis Transient` first)\n";
        return -1;
    }
    Domain* domain = cmds->getDomain();

    int result = ladruno_overlay::LadrunoStaggeredRun(
        dia, domain, nSteps, dt, tol, maxIter, pScale, verbose);

    if (result < 0)
        opserr << "OpenSees > LadrunoStaggeredAnalyze failed, returned: " << result
               << " error flag\n";

    numdata = 1;
    if (OPS_SetIntOutput(&numdata, &result, true) < 0) {
        opserr << "WARNING LadrunoStaggeredAnalyze -- failed to set output\n";
        return -1;
    }
    return 0;
}

int OPS_modalDamping()
{
    if (cmds == 0) return 0;
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING modalDamping ?factor - not enough arguments to command\n";
	return -1;
    }

    int numEigen = cmds->getNumEigen();
    EigenSOE* theEigenSOE = cmds->getEigenSOE();

    if (numEigen == 0 || theEigenSOE == 0) {
	opserr << "WARNING modalDamping - eigen command needs to be called first - NO MODAL DAMPING APPLIED\n ";
	return -1;
    }

    int numModes = OPS_GetNumRemainingInputArgs();
    if (numModes != 1 && numModes < numEigen) {
      opserr << "WARNING modalDamping - fewer damping factors than modes were specified\n";
      opserr << "                     - zero damping will be applied to un-specified modes" << endln;
    }
    if (numModes > numEigen) {
      opserr << "WARNING modalDamping - more damping factors than modes were specifed\n";
      opserr << "                     - ignoring additional damping factors" << endln;
    }    

    double factor;
    Vector modalDampingValues(numEigen);
    int numdata = 1;

    //
    // read in values and set factors
    //
    if (numModes == 1) {
      if (OPS_GetDoubleInput(&numdata, &factor) < 0) {
	opserr << "WARNING modalDamping - could not read factor for all modes \n";
	return -1;
      }
      for (int i = 0; i < numEigen; i++)
	modalDampingValues(i) = factor;
    }
    else {
      for (int i = 0; i < numModes; i++) {
	if (OPS_GetDoubleInput(&numdata, &factor) < 0) {
	  opserr << "WARNING modalDamping - could not read factor for mode " << i+1 << endln;
	  return -1;
	}
	modalDampingValues(i) = factor;
      }
      for (int i = numModes; i < numEigen; i++)
	modalDampingValues(i) = 0.0;
    }

    Domain* theDomain = OPS_GetDomain();
    if (theDomain != 0) {
	theDomain->setModalDampingFactors(&modalDampingValues, true);
    }

    return 0;
}

int OPS_modalDampingQ()
{
    if (cmds == 0) return 0;
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING modalDampingQ ?factor - not enough arguments to command\n";
	return -1;
    }

    int numEigen = cmds->getNumEigen();
    EigenSOE* theEigenSOE = cmds->getEigenSOE();

    if (numEigen == 0 || theEigenSOE == 0) {
	opserr << "WARNING modalDampingQ - eigen command needs to be called first - NO MODAL DAMPING APPLIED\n ";
	return -1;
    }

    int numModes = OPS_GetNumRemainingInputArgs();
    if (numModes != 1 && numModes < numEigen) {
      opserr << "WARNING modalDampingQ - fewer damping factors than modes were specified\n";
      opserr << "                      - zero damping will be applied to un-specified modes" << endln;
    }
    if (numModes > numEigen) {
      opserr << "WARNING modalDampingQ - more damping factors than modes were specifed\n";
      opserr << "                      - ignoring additional damping factors" << endln;
    }
    
    double factor;
    Vector modalDampingValues(numEigen);
    int numdata = 1;

    //
    // read in values and set factors
    //
    if (numModes == 1) {
      if (OPS_GetDoubleInput(&numdata, &factor) < 0) {
	opserr << "WARNING modalDampingQ - could not read factor for all modes \n";
	return -1;
      }
      for (int i = 0; i < numEigen; i++)
	modalDampingValues(i) = factor;
    }
    else {
      for (int i = 0; i < numModes; i++) {
	if (OPS_GetDoubleInput(&numdata, &factor) < 0) {
	  opserr << "WARNING modalDampingQ - could not read factor for mode " << i+1 << endln;
	  return -1;
	}
	modalDampingValues(i) = factor;
      }
      for (int i = numModes; i < numEigen; i++)
	modalDampingValues(i) = 0.0;
    }

    Domain* theDomain = OPS_GetDomain();
    if (theDomain != 0) {
	theDomain->setModalDampingFactors(&modalDampingValues, false);
    }

    return 0;
}

int OPS_neesMetaData()
{
    if (cmds == 0) return 0;
    if (OPS_GetNumRemainingInputArgs() < 1) {
	opserr << "WARNING missing args \n";
	return -1;
    }

    SimulationInformation* simulationInfo = cmds->getSimulationInformation();
    if (simulationInfo == 0) return -1;

    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();

	if ((strcmp(flag,"-title") == 0) || (strcmp(flag,"-Title") == 0)
	    || (strcmp(flag,"-TITLE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->setTitle(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-contact") == 0) || (strcmp(flag,"-Contact") == 0)
		   || (strcmp(flag,"-CONTACT") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->setContact(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-description") == 0) || (strcmp(flag,"-Description") == 0)
		   || (strcmp(flag,"-DESCRIPTION") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->setDescription(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-modelType") == 0) || (strcmp(flag,"-ModelType") == 0)
		   || (strcmp(flag,"-MODELTYPE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->addModelType(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-analysisType") == 0) || (strcmp(flag,"-AnalysisType") == 0)
		   || (strcmp(flag,"-ANALYSISTYPE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->addAnalysisType(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-elementType") == 0) || (strcmp(flag,"-ElementType") == 0)
		   || (strcmp(flag,"-ELEMENTTYPE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->addElementType(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-materialType") == 0) || (strcmp(flag,"-MaterialType") == 0)
		   || (strcmp(flag,"-MATERIALTYPE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->addMaterialType(OPS_GetString());
	    }
	} else if ((strcmp(flag,"-loadingType") == 0) || (strcmp(flag,"-LoadingType") == 0)
		   || (strcmp(flag,"-LOADINGTYPE") == 0)) {
	    if (OPS_GetNumRemainingInputArgs() > 0) {
		simulationInfo->addLoadingType(OPS_GetString());
	    }
	} else {
	    opserr << "WARNING unknown arg type: " << flag << endln;
	    return -1;
	}
    }
    return 0;
}

int OPS_defaultUnits()
{
    if (OPS_GetNumRemainingInputArgs() < 6) {
        opserr << "WARNING defaultUnits - missing a unit type want: defaultUnits -Force type? -Length type? -Time type?\n";
        return -1;
    }

    const char *force = 0;
    const char *length = 0;
    const char *time = 0;
    const char *temperature = "N/A";

    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* unitType = OPS_GetString();

        if ((strcmp(unitType, "-force") == 0) || (strcmp(unitType, "-Force") == 0)
            || (strcmp(unitType, "-FORCE") == 0)) {
            force = OPS_GetString();
        }
        else if ((strcmp(unitType, "-length") == 0) || (strcmp(unitType, "-Length") == 0)
            || (strcmp(unitType, "-LENGTH") == 0)) {
            length = OPS_GetString();
        }
        else if ((strcmp(unitType, "-time") == 0) || (strcmp(unitType, "-Time") == 0)
            || (strcmp(unitType, "-TIME") == 0)) {
            time = OPS_GetString();
        }
        else if ((strcmp(unitType, "-temperature") == 0) || (strcmp(unitType, "-Temperature") == 0)
            || (strcmp(unitType, "-TEMPERATURE") == 0) || (strcmp(unitType, "-temp") == 0)
            || (strcmp(unitType, "-Temp") == 0) || (strcmp(unitType, "-TEMP") == 0)) {
            temperature = OPS_GetString();
        }
        else {
            opserr << "WARNING defaultUnits - unrecognized unit: " << unitType << " want: defaultUnits -Force type? -Length type? -Time type?\n";
            return -1;
        }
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
        return -1;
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
        return -1;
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
        return -1;
    }

    kip = lb / 0.001;
    n = lb / 4.4482216152605;
    kn = lb / 0.0044482216152605;
    mn = lb / 0.0000044482216152605;
    kgf = lb / (4.4482216152605/9.80665);
    tonf = lb / (4.4482216152605/9.80665/1000.0);

    ft = in * 12.0;
    mm = in / 25.4;
    cm = in / 2.54;
    m = in / 0.0254;

    msec = sec * 0.001;

    char string[50];
    DL_Interpreter* theInter = cmds->getInterpreter();
    if (theInter == 0) return -1;

    sprintf(string, "lb = %.18e", lb);   theInter->runCommand(string);
    sprintf(string, "lbf = %.18e", lb);   theInter->runCommand(string);
    sprintf(string, "kip = %.18e", kip);   theInter->runCommand(string);
    sprintf(string, "N = %.18e", n);   theInter->runCommand(string);
    sprintf(string, "kN = %.18e", kn);   theInter->runCommand(string);
    sprintf(string, "Newton = %.18e", n);   theInter->runCommand(string);
    sprintf(string, "kNewton = %.18e", kn);   theInter->runCommand(string);
    sprintf(string, "MN = %.18e", mn);   theInter->runCommand(string);
    sprintf(string, "kgf = %.18e", kgf);   theInter->runCommand(string);
    sprintf(string, "tonf = %.18e", tonf);   theInter->runCommand(string);

    //sprintf(string, "in = %.18e", in);   theInter->runCommand(string);  // "in" is a keyword in Python
    sprintf(string, "inch = %.18e", in);   theInter->runCommand(string);
    sprintf(string, "ft = %.18e", ft);   theInter->runCommand(string);
    sprintf(string, "mm = %.18e", mm);   theInter->runCommand(string);
    sprintf(string, "cm = %.18e", cm);   theInter->runCommand(string);
    sprintf(string, "m = %.18e", m);   theInter->runCommand(string);
    sprintf(string, "meter = %.18e", m);   theInter->runCommand(string);

    sprintf(string, "sec = %.18e", sec);   theInter->runCommand(string);
    sprintf(string, "msec = %.18e", msec);   theInter->runCommand(string);

    double g = 32.174049*ft / (sec*sec);
    sprintf(string, "g = %.18e", g);   theInter->runCommand(string);
    sprintf(string, "kg = %.18e", n*sec*sec / m);   theInter->runCommand(string);
    sprintf(string, "Mg = %.18e", 1e3*n*sec*sec / m);   theInter->runCommand(string);
    sprintf(string, "slug = %.18e", lb*sec*sec / ft);   theInter->runCommand(string);
    sprintf(string, "Pa = %.18e", n / (m*m));   theInter->runCommand(string);
    sprintf(string, "kPa = %.18e", 1e3*n / (m*m));   theInter->runCommand(string);
    sprintf(string, "MPa = %.18e", 1e6*n / (m*m));   theInter->runCommand(string);
    sprintf(string, "psi = %.18e", lb / (in*in));   theInter->runCommand(string);
    sprintf(string, "ksi = %.18e", kip / (in*in));   theInter->runCommand(string);
    sprintf(string, "psf = %.18e", lb / (ft*ft));   theInter->runCommand(string);
    sprintf(string, "ksf = %.18e", kip / (ft*ft));   theInter->runCommand(string);
    sprintf(string, "pcf = %.18e", lb / (ft*ft*ft));   theInter->runCommand(string);
    sprintf(string, "in2 = %.18e", in*in);   theInter->runCommand(string);
    sprintf(string, "ft2 = %.18e", ft*ft);   theInter->runCommand(string);
    sprintf(string, "mm2 = %.18e", mm*mm);   theInter->runCommand(string);
    sprintf(string, "cm2 = %.18e", cm*cm);   theInter->runCommand(string);
    sprintf(string, "m2 = %.18e", m*m);   theInter->runCommand(string);
    sprintf(string, "in4 = %.18e", in*in*in*in);   theInter->runCommand(string);
    sprintf(string, "ft4 = %.18e", ft*ft*ft*ft);   theInter->runCommand(string);
    sprintf(string, "mm4 = %.18e", mm*mm*mm*mm);   theInter->runCommand(string);
    sprintf(string, "cm4 = %.18e", cm*cm*cm*cm);   theInter->runCommand(string);
    sprintf(string, "m4 = %.18e", m*m*m*m);   theInter->runCommand(string);
    sprintf(string, "pi = %.18e", 2.0*asin(1.0));   theInter->runCommand(string);
    sprintf(string, "PI = %.18e", 2.0*asin(1.0));   theInter->runCommand(string);

    SimulationInformation* simulationInfo = cmds->getSimulationInformation();
    if (simulationInfo == 0) return -1;

    simulationInfo->setForceUnit(force);
    simulationInfo->setLengthUnit(length);
    simulationInfo->setTimeUnit(time);
    simulationInfo->setTemperatureUnit(temperature);

    return 0;
}

int OPS_totalCPU()
{
    if (cmds == 0) return 0;
    EquiSolnAlgo* theAlgorithm = cmds->getAlgorithm();
    if (theAlgorithm == 0) {
	opserr << "WARNING no algorithm is set\n";
	return -1;
    }

    double value = theAlgorithm->getTotalTimeCPU();
    int numdata = 1;
    if (OPS_SetDoubleOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return 0;
}

int OPS_solveCPU()
{
    if (cmds == 0) return 0;
    EquiSolnAlgo* theAlgorithm = cmds->getAlgorithm();
    if (theAlgorithm == 0) {
	opserr << "WARNING no algorithm is set\n";
	return -1;
    }

    double value = theAlgorithm->getSolveTimeCPU();
    int numdata = 1;
    if (OPS_SetDoubleOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return 0;
}

int OPS_accelCPU()
{
    if (cmds == 0) return 0;
    EquiSolnAlgo* theAlgorithm = cmds->getAlgorithm();
    if (theAlgorithm == 0) {
	opserr << "WARNING no algorithm is set\n";
	return -1;
    }

    double value = theAlgorithm->getAccelTimeCPU();
    int numdata = 1;
    if (OPS_SetDoubleOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return 0;
}

int OPS_numFact()
{
    if (cmds == 0) return 0;
    EquiSolnAlgo* theAlgorithm = cmds->getAlgorithm();
    if (theAlgorithm == 0) {
	opserr << "WARNING no algorithm is set\n";
	return -1;
    }

    double value = theAlgorithm->getNumFactorizations();
    int numdata = 1;
    if (OPS_SetDoubleOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return 0;
}

int OPS_numIter()
{
    if (cmds == 0) return 0;
    EquiSolnAlgo* theAlgorithm = cmds->getAlgorithm();
    if (theAlgorithm == 0) {
	opserr << "WARNING no algorithm is set\n";
	return -1;
    }

    int value = theAlgorithm->getNumIterations();
    int numdata = 1;
    if (OPS_SetIntOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return value;
}

int OPS_criticalTimeStep()
{
    if (cmds == 0) return 0;
    TransientIntegrator* ti = cmds->getTransientIntegrator();
    if (ti == 0) {
	opserr << "WARNING criticalTimeStep - no transient integrator is set\n";
	return -1;
    }
    // <=0 for integrators that do not provide one (e.g. not an explicit
    // scheme, or the critical step has not been computed yet -- use the
    // integrator's '-cfl' option to enable computation)
    double value = ti->getCriticalTimeStep();
    int numdata = 1;
    if (OPS_SetDoubleOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING criticalTimeStep - failed to set output\n";
	return -1;
    }
    return 0;
}

// Ladruno ADR46: complex/state-space modal analysis (LadrunoComplexEigen).
// Two entries, one engine:
//   complexEigen [numModes] [-numModes p] [-tol eps]
//     P1 domain path — closed-form Rayleigh (alphaM/betaK) projection on the
//     last `eigen` result (requires a prior 'eigen N' and 'rayleigh' with
//     betaKinit == betaKcomm == 0; element/material dampers arrive at P2).
//   complexEigen -qz p <p*p Mt> <p*p Ct> <p*p Kt> [-tol eps]   (row-major)
//     P0 kernel/debug path — solve an explicitly-given reduced pencil
//     (the oracle-verification entry; also Tier-2 of the test battery).
// Both return 7 doubles per reported mode:
//   {omega0, omegaD, zeta, Re(lambda), Im(lambda), kind, resid}
// with kind 0=underdamped (one entry per conjugate pair), 1=overdamped,
// 2=rigid, and resid = ||(lambda^2 Mt + lambda Ct + Kt) z|| the per-mode
// quality metric (ties the reported lambda to ITS eigenvector — catches
// conjugate-pairing mistakes). See
// Ladruno_implementation/46_ladruno_complex_modal_adr.md.
int OPS_complexEigen()
{
    if (cmds == 0) return 0;

    std::vector<LadrunoComplexEigen::ComplexMode> cmodes;
    int numdata = 1;

    // peek the first token (if any) to pick the entry. NOTE: must be
    // OPS_GetStringFromAll — under openseespy a bare-int arg (complexEigen(2))
    // makes OPS_GetString return "Invalid String Input!" instead of the token.
    char optBuf[64];
    const char* opt = nullptr;
    if (OPS_GetNumRemainingInputArgs() > 0)
	opt = OPS_GetStringFromAll(optBuf, 64);

    if (opt != nullptr && strcmp(opt, "-qz") == 0) {

    int p = 0;
    if (OPS_GetIntInput(&numdata, &p) < 0 || p < 1 || p > 500) {
	opserr << "WARNING complexEigen -qz: cannot read a valid pencil size p "
	       << "(1..500)\n";
	return -1;
    }

    const int pp = p * p;
    if (OPS_GetNumRemainingInputArgs() < 3 * pp) {
	opserr << "WARNING complexEigen -qz " << p << ": expected " << 3 * pp
	       << " matrix entries (row-major Mt, Ct, Kt), got "
	       << OPS_GetNumRemainingInputArgs() << "\n";
	return -1;
    }

    Matrix Mt(p, p), Ct(p, p), Kt(p, p);
    Matrix* mats[3] = {&Mt, &Ct, &Kt};
    for (int m = 0; m < 3; m++) {
	std::vector<double> flat(static_cast<size_t>(pp));
	numdata = pp;
	if (OPS_GetDoubleInput(&numdata, flat.data()) < 0) {
	    opserr << "WARNING complexEigen -qz: cannot read matrix " << m
		   << " entries\n";
	    return -1;
	}
	for (int i = 0; i < p; i++)
	    for (int j = 0; j < p; j++)
		(*mats[m])(i, j) = flat[static_cast<size_t>(i) * p + j];
    }

    double tol = 1.0e-8;
    while (OPS_GetNumRemainingInputArgs() > 0) {
	const char* flag = OPS_GetString();
	if (strcmp(flag, "-tol") == 0 &&
	    OPS_GetNumRemainingInputArgs() > 0) {
	    numdata = 1;
	    if (OPS_GetDoubleInput(&numdata, &tol) < 0) {
		opserr << "WARNING complexEigen -qz: cannot read -tol value\n";
		return -1;
	    }
	} else {
	    opserr << "WARNING complexEigen -qz: unknown option '" << flag
		   << "'\n";
	    return -1;
	}
    }

    if (LadrunoComplexEigen::solveReducedPencil(Mt, Ct, Kt, cmodes, tol) < 0) {
	opserr << "WARNING complexEigen -qz: reduced-pencil solve failed\n";
	return -1;
    }

    } else {

    // domain path: complexEigen [numModes] [-numModes p] [-tol eps]
    //                           [-closedForm]
    // default = P2 Route B (assembled projection: scoped Rayleigh,
    // betaK0/betaKc, material dampers, nodal alphaM all captured);
    // -closedForm = P1 Route A (global-Rayleigh diagonal closed form).
    int numModes = 0;   // 0 = all modes from the last eigen run
    double tol = 1.0e-8;
    bool closedForm = false;
    while (true) {
	if (opt == nullptr) {
	    if (OPS_GetNumRemainingInputArgs() <= 0) break;
	    opt = OPS_GetStringFromAll(optBuf, 64);
	}
	if (strcmp(opt, "-closedForm") == 0) {
	    closedForm = true;
	} else if (strcmp(opt, "-numModes") == 0 &&
	    OPS_GetNumRemainingInputArgs() > 0) {
	    numdata = 1;
	    if (OPS_GetIntInput(&numdata, &numModes) < 0 || numModes < 1) {
		opserr << "WARNING complexEigen: cannot read a valid "
		       << "-numModes value\n";
		return -1;
	    }
	} else if (strcmp(opt, "-tol") == 0 &&
		   OPS_GetNumRemainingInputArgs() > 0) {
	    numdata = 1;
	    if (OPS_GetDoubleInput(&numdata, &tol) < 0) {
		opserr << "WARNING complexEigen: cannot read -tol value\n";
		return -1;
	    }
	} else {
	    // bare positive integer = numModes (eigen-style ergonomics)
	    char* end = nullptr;
	    const long v = strtol(opt, &end, 10);
	    if (end != nullptr && *end == '\0' && v > 0) {
		numModes = static_cast<int>(v);
	    } else {
		opserr << "WARNING complexEigen: unknown option '" << opt
		       << "'\n";
		return -1;
	    }
	}
	opt = nullptr;
    }

    Domain* theDomain = cmds->getDomain();
    if (theDomain == 0) {
	opserr << "WARNING complexEigen: no domain\n";
	return -1;
    }
    if (LadrunoComplexEigen::solveFromDomain(*theDomain, numModes,
					     cmodes, tol, closedForm) < 0)
	return -1;

    }

    std::vector<double> out;
    out.reserve(cmodes.size() * 7);
    for (const LadrunoComplexEigen::ComplexMode &mk : cmodes) {
	out.push_back(mk.omega0);
	out.push_back(mk.omegaD);
	out.push_back(mk.zeta);
	out.push_back(mk.lambdaRe);
	out.push_back(mk.lambdaIm);
	out.push_back(static_cast<double>(mk.kind));
	out.push_back(mk.resid);
    }

    int numOut = static_cast<int>(out.size());
    if (OPS_SetDoubleOutput(&numOut, out.data(), false) < 0) {
	opserr << "WARNING complexEigen -qz: failed to set output\n";
	return -1;
    }
    return 0;
}

int OPS_systemSize()
{
    if (cmds == 0) return 0;
    LinearSOE* theSOE = cmds->getSOE();
    if (theSOE == 0) {
	opserr << "WARNING no system is set\n";
	return -1;
    }

    int value = theSOE->getNumEqn();
    int numdata = 1;
    if (OPS_SetIntOutput(&numdata, &value, true) < 0) {
	opserr << "WARNING failed to set output\n";
	return -1;
    }

    return 0;
}

int OPS_domainCommitTag() {
    if (cmds == 0) {
        return 0;
    }

    int commitTag = cmds->getDomain()->getCommitTag();
    int numdata = 1;
    if (OPS_GetNumRemainingInputArgs() > 0) {
        if (OPS_GetIntInput(&numdata, &commitTag) < 0) {
            opserr << "WARNING: failed to get commitTag\n";
            return -1;
        }
        cmds->getDomain()->setCommitTag(commitTag);
    }
    if (OPS_SetIntOutput(&numdata, &commitTag, true) < 0) {
        opserr << "WARNING failed to set commitTag\n";
        return 0;
    }

    return 0;
}

void* OPS_ParallelRCM() {

#ifdef _PARALLEL_INTERPRETERS
    ParallelNumberer *theParallelNumberer = 0;
    if (cmds == 0) return theParallelNumberer;

    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();

    RCM *theRCM = new RCM(false);
    theParallelNumberer = new ParallelNumberer(*theRCM);
    theParallelNumberer->setProcessID(rank);
    theParallelNumberer->setChannels(numChannels, channels);

    return theParallelNumberer;
#else
    return 0;
#endif

}

// Ladruno (ADR-74): factory twins of OPS_ParallelRCM for the O(V) numberer.
void* OPS_LadrunoParallelRCM() {

#ifdef _PARALLEL_INTERPRETERS
    LadrunoParallelNumberer *theLadrunoNumberer = 0;
    if (cmds == 0) return theLadrunoNumberer;

    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();

    RCM *theRCM = new RCM(false);
    theLadrunoNumberer = new LadrunoParallelNumberer(*theRCM);
    theLadrunoNumberer->setProcessID(rank);
    theLadrunoNumberer->setChannels(numChannels, channels);

    return theLadrunoNumberer;
#else
    return 0;
#endif

}

void* OPS_LadrunoParallelPlain() {

#ifdef _PARALLEL_INTERPRETERS
    LadrunoParallelNumberer *theLadrunoNumberer = 0;
    if (cmds == 0) return theLadrunoNumberer;

    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();

    theLadrunoNumberer = new LadrunoParallelNumberer();
    theLadrunoNumberer->setProcessID(rank);
    theLadrunoNumberer->setChannels(numChannels, channels);

    return theLadrunoNumberer;
#else
    return 0;
#endif

}

void* OPS_ParallelNumberer() {

#ifdef _PARALLEL_INTERPRETERS
    ParallelNumberer *theParallelNumberer = 0;
    if (cmds == 0) return theParallelNumberer;

    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();

    theParallelNumberer = new ParallelNumberer;
    theParallelNumberer->setProcessID(rank);
    theParallelNumberer->setChannels(numChannels, channels);

    return theParallelNumberer;
#else
    return 0;
#endif
}

void* OPS_ParallelDisplacementControl() {
#ifdef _PARALLEL_INTERPRETERS
    DistributedDisplacementControl *theDDC = 0;
    if (cmds == 0) {
        return theDDC;
    }
    int idata[3];
    double ddata[3];

    if (OPS_GetNumRemainingInputArgs() < 3) {
        opserr << "WARNING integrator DistributedDisplacementControl node dof dU \n";
        opserr << "<Jd minIncrement maxIncrement>\n";
        return 0;
    }

    int num = 2;
    if (OPS_GetIntInput(&num, &idata[0]) < 0) {
        opserr << "WARNING: failed to get node and dof\n";
        return 0;
    }
    num = 1;
    if (OPS_GetDoubleInput(&num, &ddata[0]) < 0) {
        opserr << "WARNING: failed to get dU\n";
        return 0;
    }
    if (OPS_GetNumRemainingInputArgs() >= 3) {
        num = 1;
        if (OPS_GetIntInput(&num, &idata[2]) < 0) {
            opserr << "WARNING: failed to get Jd\n";
            return 0;
        }
        num = 2;
        if (OPS_GetDoubleInput(&num, &ddata[1]) < 0) {
            opserr << "WARNING: failed to get min and max\n";
            return 0;
        }
    } else {
        idata[2] = 1;
        ddata[1] = ddata[0];
        ddata[2] = ddata[0];
    }

    theDDC = new DistributedDisplacementControl(idata[0], idata[1]-1,
                                                ddata[0], idata[2],
                                                ddata[1], ddata[2]);
    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();
    theDDC->setProcessID(rank);
    theDDC->setChannels(numChannels, channels);
    return theDDC;
#else
    return 0;
#endif

}

// Ladruno ADR-75 P1b: `system Pardiso`.
//
// Threading is deliberately NOT a SETTABLE option here: MKL takes its thread
// count from MKL_NUM_THREADS / OMP_NUM_THREADS (set before the process
// starts), which is the documented mechanism, so no flag on this command sets
// it. `-stats`/`-pardisoStats` DOES read it back for the log (via
// mkl_get_max_threads(), in PARDISOGenLinSolver.cpp — the same call
// ProfilerRunMeta.h already uses for the profiler's run header) — reporting
// what MKL resolved is not the same commitment as exposing a control lever,
// and TIMs PM-01 D26 wants the thread count sitting next to the factorization
// memory/fill number it is a log for. Note the solver itself threads only the
// FACTOR/SOLVE — assembly and element state determination stay single-
// threaded (ADR-75 Lane 3 is the axis for those), so expect a win only on
// solve-bound models (the 3D-solid lane).
//
// Ladruno ADR-75 P1d: `-matrixType 0|1|2` selects the factorization mode, using
// the SAME numbering as `system Mumps -matrixType`:
//
//   0  unsymmetric        (default)  full CSR,             PARDISO mtype  11
//   1  symmetric pos.def.            upper-triangle CSR,   PARDISO mtype   2
//   2  symmetric general              upper-triangle CSR,   PARDISO mtype  -2
//
// `-symmetric` is an alias for 2 and `-spd` for 1. Type 2 (indefinite, LDL^T
// with Bunch-Kaufman pivoting) is the right symmetric choice for structural
// tangents — a softening or buckling model IS indefinite and type 1 will fail
// on it with a zero pivot.
//
// The default stays UNSYMMETRIC on purpose. ADR-75 §3 requires the symmetric
// win to be measured rather than assumed: the one symmetric solver already
// measurable in this fork (`SparseSYM`) is 2.10x SLOWER than unsymmetric
// UmfPack on Lane B. And the fork's contact / non-associated-flow / follower-
// load tangents are genuinely unsymmetric, where half-storage silently solves
// the WRONG system (only the col >= row half is read — see PARDISOGenLinSOE.h).
void* OPS_PARDISOGenLinSolver() {
#ifdef _PARDISO
    int matType = 0;      // Ladruno ADR-75 P1d: unsymmetric unless asked
    int statsFlag = 0;    // Ladruno ADR-75 P1k: -stats/-pardisoStats dumps
                          // PARDISO's fill/memory/flop counters after every
                          // numeric factorization (see setStats() in the header)
    int krylovDigits = 0; // Ladruno ADR-75 P1e: -krylov <L>, 0 = direct only
    int refineSteps = 2;  // Ladruno WP-260a: -refine <k> (iparm[7], default 2)
    int cnrBranch = -1;   // Ladruno WP-132: -deterministic / -cbwr <BRANCH>
    int cnrKeepEnv = 0;   // Ladruno WP-132: bare -deterministic keeps MKL_CBWR
    int strictSym = 0;    // Ladruno WP-221: -strictSymmetry

    // Ladruno ADR-75 P2b lesson, applied pre-emptively: "> 0", not "> 1" — the
    // bare flags (-symmetric/-spd/-stats/-pardisoStats) take no value, so a
    // "> 1" bound would silently drop a trailing one.
    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetString();
        int num = 1;
        if (strcmp(opt, "-matrixType") == 0) {
            // Ladruno ADR-75 P1d: a parse failure must NOT return 0 here.
            // Returning 0 leaves `theSOE` null, and OpenSees then falls back to
            // the DEFAULT ProfileSPDLinSOE with only a warning — on a 3D solid
            // mesh that is catastrophically slow (skyline storage), so the run
            // appears to work and silently reports a different solver's cost.
            // Found the hard way: openseespy `system('Pardiso','-matrixType','2')`
            // with a STRING value fails OPS_GetIntInput and sent a Lane-B bench
            // into ProfileSPD for 25 minutes. Degrade to unsymmetric instead —
            // which is what the warning has always claimed. (`system Mumps` has
            // the same self-contradictory return-0-after-"assumed" path.)
            if (OPS_GetIntInput(&num, &matType) < 0) {
                opserr << "WARNING system Pardiso - failed to get -matrixType "
                          "(pass it as an INT, not a string). Unsymmetric "
                          "matrix assumed\n";
                matType = 0;
                continue;
            }
            if (matType < 0 || matType > 2) {
                opserr << "WARNING system Pardiso - wrong -matrixType value ("
                       << matType << "). Unsymmetric matrix assumed\n";
                matType = 0;
            }
        } else if (strcmp(opt, "-symmetric") == 0) {
            matType = 2;
        } else if (strcmp(opt, "-spd") == 0) {
            matType = 1;
        } else if (strcmp(opt, "-strictSymmetry") == 0) {
            // Ladruno WP-221: a bare flag. With half-storage (-matrixType
            // 1|2) the asymmetry guard checks EVERY assembly and a detected
            // asymmetry makes the solve fail (analyze/eigen return non-zero)
            // instead of solving the reflected system. On the full CSR
            // (-matrixType 0) nothing is discarded, so static solves are
            // unaffected, but an `eigen` of an unsymmetric K still fails:
            // ARPACK is symmetric whatever the storage (ArpackSOE::solve).
            strictSym = 1;
        } else if (strcmp(opt, "-stats") == 0 || strcmp(opt, "-pardisoStats") == 0) {
            // Ladruno ADR-75 P1k: `-pardisoStats` is a spelled-out alias for
            // `-stats`, matching the `-stats`/`-mumpsStats` pair `system Mumps`
            // already offers below — a bare flag, consuming no value.
            statsFlag = 1;
        } else if (strcmp(opt, "-krylov") == 0) {
            // Ladruno ADR-75 P1e: takes an INT (Intel's L, eps_CGS = 10^-L).
            // Deliberately value-taking rather than a bare flag with a default:
            // the useful L is model-dependent, and the same "degrade, never
            // return 0" rule as -matrixType applies to a parse failure.
            if (OPS_GetIntInput(&num, &krylovDigits) < 0) {
                opserr << "WARNING system Pardiso - failed to get -krylov "
                          "digits (pass an INT, e.g. -krylov 6). CGS "
                          "preconditioning disabled\n";
                krylovDigits = 0;
                continue;
            }
        } else if (strcmp(opt, "-refine") == 0) {
            // Ladruno WP-260a: max iterative-refinement steps (iparm[7], default 2).
            // Fail closed (WP-172 turns null factory return into an error, matching
            // OPS_MumpsSolver -refine). Note: -refine 0 keeps a 2-step guard on
            // perturbed pivots (iparm[13] > 0) but does NOT cover ill-conditioned
            // matrices without perturbed pivots (trades solve accuracy for time).
            if (OPS_GetNumRemainingInputArgs() < 1 ||
                OPS_GetIntInput(&num, &refineSteps) < 0 ||
                refineSteps < 0) {
                opserr << "WARNING system Pardiso - -refine needs an integer >= 0\n";
                return 0;
            }
        } else if (strcmp(opt, "-deterministic") == 0) {
            // Ladruno WP-132 (TIMs F22): MKL CNR on the AUTO branch; a branch
            // the MKL_CBWR environment variable already fixed is kept. Bare
            // flag. Does not override an explicit -cbwr.
            if (cnrBranch < 0) {
                cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName("AUTO");
                cnrKeepEnv = 1;
            }
        } else if (strcmp(opt, "-cbwr") == 0) {
            // Ladruno WP-132: explicit MKL CBWR branch (MKL_CBWR spellings,
            // optionally ",STRICT"); implies -deterministic. Same "degrade,
            // never return 0" rule as -matrixType: an unknown name falls back
            // to AUTO (still reproducible on ONE machine) with a warning.
            if (OPS_GetNumRemainingInputArgs() < 1) {
                opserr << "WARNING system Pardiso - -cbwr given with no branch "
                          "name; using AUTO\n";
                cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName("AUTO");
                cnrKeepEnv = 0;
                continue;
            }
            const char *name = OPS_GetString();
            cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName(name);
            cnrKeepEnv = 0;
            if (cnrBranch < 0) {
                opserr << "WARNING system Pardiso - unknown -cbwr branch " << name
                       << " (use the MKL_CBWR spellings: AUTO, COMPATIBLE, "
                          "SSE4_2, AVX, AVX2, AVX512, AVX512_E1, AVX10[,STRICT]); "
                          "using AUTO\n";
                cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName("AUTO");
            }
        } else {
            opserr << "WARNING system Pardiso - unknown option " << opt
                   << ", ignored\n";
        }
    }

    // NB: `theSOE` is a MEMBER of OpenSeesCommands (OpenSeesCommands.h:178), not
    // a file-scope global, so a free factory like this one cannot assign it —
    // the caller stores what we return. (The serial `#else` branch of
    // OPS_MumpsSolver() below still does `theSOE = new MumpsSOE(...)`, which is
    // the same undeclared-identifier bug; it survives only because _MUMPS is
    // never defined without _PARALLEL_INTERPRETERS — i.e. more evidence the
    // serial MUMPS path has never been compiled. Ladruno ADR-75.)
    PARDISOGenLinSolver *theSolver = new PARDISOGenLinSolver();
    theSolver->setStats(statsFlag);
    theSolver->setKrylov(krylovDigits);   // Ladruno ADR-75 P1e
    theSolver->setRefine(refineSteps);    // Ladruno WP-260a
    // Ladruno WP-132: a refused CNR mode has already warned (with the
    // MKL_CBWR relaunch fix); degrade rather than return 0 — the solver still
    // runs, and its first-solve notice repeats "CNR NOT ACTIVE" in the log.
    if (cnrBranch >= 0)
        theSolver->setDeterministic(cnrBranch, cnrKeepEnv);
    PARDISOGenLinSOE *thePardisoSOE = new PARDISOGenLinSOE(*theSolver, matType);
    thePardisoSOE->setStrictSymmetry(strictSym);   // Ladruno WP-221
    return thePardisoSOE;
#else
    opserr << "WARNING system Pardiso - this build has no MKL; "
              "use UmfPack (or rebuild with MKL)\n";
    return 0;
#endif
}

void* OPS_MumpsSolver() {
    int icntl14 = 20;
    int icntl7 = 7;
    int matType = 0; // 0: unsymmetric, 1: symmetric positive definite, 2: symmetric general
    int commColor = -1;        // Ladruno ADR43 P3a: -commSplit color (>=0 enables)
    int icntl35 = 0;           // Ladruno ADR-75 P2: BLR off by default
    double cntl7 = 0.0;        // Ladruno ADR-75 P2: BLR dropping tolerance
    int mumpsStats = 0;        // Ladruno ADR-75 P2b: -stats dumps INFOG/RINFOG
    int mumpsPrecision = 0;    // Ladruno WP-194: -precision single|double (-mixed)
    int mumpsRefine = 0;       // Ladruno WP-194: -refine k
    bool mumpsSawRefine = false;
    // Ladruno ADR43 P3a: loop guard was "> 2", which silently skipped parsing
    // when exactly one "-opt value" pair remained (the common openseespy
    // system('Mumps','-ICNTL14',n) spelling) — every option needed opt+value,
    // so "> 1" was the correct bound at the time.
    // Ladruno ADR-75 P2b: that "every option takes a value" premise no longer
    // holds — `-stats` is a bare FLAG, and with "> 1" a trailing `-stats` (the
    // natural place to put it) would never be parsed. "> 0" is now correct: a
    // value-taking option still reads its value inside the body, and the loop
    // simply re-checks afterwards.
    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char* opt = OPS_GetString();
        int num = 1;
        if (strcmp(opt, "-ICNTL14") == 0) {
            if (OPS_GetIntInput(&num, &icntl14) < 0) {
                opserr << "WARNING: failed to get icntl14\n";
                return 0;
            }
        } else if (strcmp(opt, "-ICNTL7") == 0) {
            if (OPS_GetIntInput(&num, &icntl7) < 0) {
                opserr << "WARNING: failed to get icntl7\n";
                return 0;
            }
        } else if (strcmp(opt, "-matrixType") == 0) {
            if (OPS_GetIntInput(&num, &matType) < 0) {
                opserr << "WARNING: failed to get -matrixType. Unsymmetric matrix assumed\n";
                return 0;
            }
            if (matType < 0 || matType > 2) {
                opserr << "Mumps Warning: wrong -matrixType value (" << matType << "). Unsymmetric matrix assumed\n";
                matType = 0;
            }
        } else if (strcmp(opt, "-BLR") == 0) {
            // Ladruno ADR-75 P2: `-BLR <eps>` turns on Block Low-Rank
            // compression of the factors with dropping tolerance eps (e.g.
            // 1e-9). ADR-75 P1c measured memory -- not time -- as the binding
            // constraint on large 3D solid models, and BLR is the cheapest
            // relief. NOTE: BLR is an APPROXIMATE factorization; it must stay
            // off for byte-identical/oracle lanes. Experts can instead drive
            // -ICNTL35/-CNTL7 directly.
            if (OPS_GetDoubleInput(&num, &cntl7) < 0) {
                opserr << "WARNING: failed to get -BLR tolerance\n";
                return 0;
            }
            if (cntl7 < 0.0) {
                opserr << "WARNING: -BLR tolerance must be >= 0\n";
                return 0;
            }
            icntl35 = 1;   // BLR factorization + solve
        } else if (strcmp(opt, "-stats") == 0 || strcmp(opt, "-mumpsStats") == 0) {
            // Ladruno ADR-75 P2b: no value token -- consume nothing further.
            mumpsStats = 1;
            continue;
        } else if (strcmp(opt, "-precision") == 0) {
            // Ladruno WP-194: factor precision; residual/update stay double.
            // Fail closed on anything but single/double.
            if (OPS_GetNumRemainingInputArgs() < 1) {
                opserr << "WARNING: -precision needs single or double\n";
                return 0;
            }
            const char* val = OPS_GetString();
            if (strcmp(val, "single") == 0 || strcmp(val, "mixed") == 0)
                mumpsPrecision = 1;
            else if (strcmp(val, "double") == 0)
                mumpsPrecision = 0;
            else {
                opserr << "WARNING: -precision takes single or double, got " << val << "\n";
                return 0;
            }
        } else if (strcmp(opt, "-mixed") == 0) {
            mumpsPrecision = 1;    // Ladruno WP-194: alias of -precision single
            continue;
        } else if (strcmp(opt, "-refine") == 0) {
            if (OPS_GetIntInput(&num, &mumpsRefine) < 0 || mumpsRefine < 0) {
                opserr << "WARNING: -refine needs an integer >= 0\n";
                return 0;
            }
            mumpsSawRefine = true;
        } else if (strcmp(opt, "-ICNTL35") == 0) {
            if (OPS_GetIntInput(&num, &icntl35) < 0) {
                opserr << "WARNING: failed to get icntl35\n";
                return 0;
            }
        } else if (strcmp(opt, "-CNTL7") == 0) {
            if (OPS_GetDoubleInput(&num, &cntl7) < 0) {
                opserr << "WARNING: failed to get cntl7\n";
                return 0;
            }
        } else if (strcmp(opt, "-commSplit") == 0) {
            // Ladruno ADR43 P3a: split MPI_COMM_WORLD by color; this rank's
            // MUMPS factor/solve then runs on the sub-communicator. The SOE's
            // B/X exchange stays on WORLD/tag-0 MPI_Channels (see the wiring
            // note below). Ranks passing the same color form one solve group;
            // every rank must call system() with SOME color (MPI_Comm_split
            // is collective over the world comm — a rank that skips it hangs).
            if (OPS_GetIntInput(&num, &commColor) < 0) {
                opserr << "WARNING: failed to get -commSplit color\n";
                return 0;
            }
            if (commColor < 0) {
                opserr << "WARNING: -commSplit color must be >= 0\n";
                return 0;
            }
        }
    }

    // Ladruno WP-194: refuse rather than factor in a precision not asked for
    if (mumpsSawRefine && mumpsPrecision == 0) {
        opserr << "WARNING: -refine applies to -precision single only\n";
        return 0;
    }

#ifdef _PARALLEL_INTERPRETERS
#ifdef _MUMPS
    MumpsParallelSOE* soe = 0;

    if (mumpsPrecision != 0 && !MumpsParallelSolver::singlePrecisionAvailable()) {
        opserr << "WARNING: -precision single needs single-precision MUMPS (libsmumps); "
                  "this build has none -- rebuild with MUMPS BUILD_SINGLE=ON, or drop the option\n";
        return 0;
    }
    MumpsParallelSolver *solver= new MumpsParallelSolver(icntl7, icntl14,
							 icntl35, cntl7,
							 mumpsStats);
    solver->setPrecision(mumpsPrecision, mumpsRefine);   // Ladruno WP-194
    soe = new MumpsParallelSOE(*solver, matType);

    if (commColor >= 0) {
        // Ladruno ADR43 P3a: sub-communicator group wiring. The group's
        // local rank 0 acts as the MUMPS host and the SOE channel hub
        // (mirroring the world-comm layout below: P0 holds a channel per
        // subordinate, each subordinate holds one channel to P0).
        int worldRank;
        MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
        MPI_Comm subComm;
        MPI_Comm_split(MPI_COMM_WORLD, commColor, worldRank, &subComm);
        solver->setCommunicator(subComm);

        int localRank, localSize;
        MPI_Comm_rank(subComm, &localRank);
        MPI_Comm_size(subComm, &localSize);

        // world ranks of the group, indexed by local rank (key=worldRank
        // makes MPI_Comm_split order the group by world rank)
        int* groupWorldRanks = new int[localSize];
        MPI_Allgather(&worldRank, 1, MPI_INT, groupWorldRanks, 1, MPI_INT,
                      subComm);

        // Wiring note: MPI_Channel hardcodes MPI_COMM_WORLD and tag 0, so
        // the SOE's B/X exchange is NOT comm-isolated — only the MUMPS
        // factor/solve is. Cross-group safety rests on (a) disjoint (src,dst)
        // pairs between groups and (b) MPI's per-envelope non-overtaking
        // guarantee where a group channel shares a (src,dst) pair with an
        // interpreter WORLD channel (numbering completes before any solve
        // starts, so the FIFO order is deterministic). True envelope
        // isolation (routing the exchange through the sub-comm) is a P3c
        // item if the FEAST orchestrator ever interleaves phases.
        // The SOE only stores the channel POINTERS (its destructor frees
        // just the array), so these MPI_Channel objects are
        // process-lifetime by design.
        if (localRank == 0) {
            int nCh = localSize - 1;
            Channel** channels = new Channel*[nCh > 0 ? nCh : 1];
            for (int i = 0; i < nCh; i++)
                channels[i] = new MPI_Channel(groupWorldRanks[i + 1]);
            soe->setProcessID(0);
            soe->setChannels(nCh, channels);
            delete[] channels;
        } else {
            Channel** channels = new Channel*[1];
            channels[0] = new MPI_Channel(groupWorldRanks[0]);
            soe->setProcessID(localRank);
            soe->setChannels(1, channels);
            delete[] channels;
        }
        delete[] groupWorldRanks;
        return soe;
    }

    MachineBroker* machine = cmds->getMachineBroker();
    Channel** channels = cmds->getChannels();
    int numChannels = cmds->getNumChannels();

    int rank = machine->getPID();
    soe->setProcessID(rank);
    soe->setChannels(numChannels, channels);
    return soe;
#endif
#else
#ifdef _MUMPS
    if (mumpsPrecision != 0) {   // Ladruno WP-194: parallel MUMPS only
        opserr << "WARNING: -precision single is implemented for the parallel MUMPS solver (openseesmp) only\n";
        return 0;
    }
    MumpsSolver *theSolver = new MumpsSolver(icntl7, icntl14);
    theSOE = new MumpsSOE(*theSolver, matType);
    return theSOE;
#endif
#endif
    return 0;
}

// Sensitivity:BEGIN /////////////////////////////////////////////

int OPS_computeGradients()
{
    Integrator* theIntegrator = 0;
    if(cmds->getStaticIntegrator() != 0) {
    	theIntegrator = cmds->getStaticIntegrator();
    } else if(cmds->getTransientIntegrator() != 0) {
    	theIntegrator = cmds->getTransientIntegrator();
    }

    if (theIntegrator == 0) {
    	opserr << "WARNING: No integrator is created\n";
    	return -1;
    }

    if (theIntegrator->computeSensitivities() < 0) {
	opserr << "WARNING: failed to compute sensitivities\n";
	return -1;
    }
    
    return 0;
}

int OPS_sensitivityAlgorithm()
{
    if (cmds == 0) return 0;

    int analysisTypeTag = 1;
    Integrator* theIntegrator = 0;
    if(cmds->getStaticIntegrator() != 0) {
    	theIntegrator = cmds->getStaticIntegrator();
    } else if(cmds->getTransientIntegrator() != 0) {
    	theIntegrator = cmds->getTransientIntegrator();
    }
    
    // 1: compute at each step (default); 2: compute by command; 
    if (OPS_GetNumRemainingInputArgs() < 1) {
    	opserr << "ERROR: Wrong number of parameters to sensitivity algorithm." << "\n";
    	return -1;
    }
    if (theIntegrator == 0) {
    	opserr << "The integrator needs to be instantiated before " << "\n"
    	       << " setting  sensitivity algorithm." << "\n";
    	return -1;
    }

    const char* type = OPS_GetString();
    if (strcmp(type,"-computeAtEachStep") == 0)
    	analysisTypeTag = 1;
    else if (strcmp(type,"-computeByCommand") == 0)
    	analysisTypeTag = 2;
    else {
    	opserr << "Unknown sensitivity algorithm option: " << type << "\n";
    	return -1;
    }

    theIntegrator->setComputeType(analysisTypeTag);
    theIntegrator->activateSensitivityKey();
	
    return 0;
}
// Sensitivity:END /////////////////////////////////////////////
