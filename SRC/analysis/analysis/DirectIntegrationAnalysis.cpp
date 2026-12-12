/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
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
                                                                        
// $Revision: 1.15 $
// $Date: 2009-05-14 22:50:52 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/analysis/DirectIntegrationAnalysis.cpp,v $
                                                                        
                                                                        
// Written: fmk 
// Created: 11/96
// Revision: A
//
// Description: This file contains the implementation of the
// DirectIntegrationAnalysis class.
//
// What: "@(#) DirectIntegrationAnalysis.C, revA"


#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <FE_EleIter.h>

#include <DirectIntegrationAnalysis.h>
#include <LadrunoMaterialStatus.h>   // Ladruno WP-278: the failed-step revert flag
#include <EquiSolnAlgo.h>
#include <AnalysisModel.h>
#include <LinearSOE.h>
#include <EigenSOE.h>
#include <DOF_Numberer.h>
#include <ConstraintHandler.h>
#include <ConvergenceTest.h>
#include <TransientIntegrator.h>
#include <Domain.h>

#include <FE_Element.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <DOF_GrpIter.h>
#include <Matrix.h>
#include <ID.h>
#include <Graph.h>
#include <profiler/ProfilerMacros.h>

// Constructor
//    sets theModel and theSysOFEqn to 0 and the Algorithm to the one supplied

DirectIntegrationAnalysis::DirectIntegrationAnalysis(Domain &the_Domain,
						     ConstraintHandler &theHandler,
						     DOF_Numberer &theNumberer,
						     AnalysisModel &theModel,
						     EquiSolnAlgo &theSolnAlgo,		   
						     LinearSOE &theLinSOE,
						     TransientIntegrator &theTransientIntegrator,
						     ConvergenceTest *theConvergenceTest,
						     int num_SubLevels, 
						     int num_SubSteps)
:TransientAnalysis(the_Domain), 
 theConstraintHandler(&theHandler),
 theDOF_Numberer(&theNumberer), 
 theAnalysisModel(&theModel), 
 theAlgorithm(&theSolnAlgo), 
 theSOE(&theLinSOE), 
 theEigenSOE(0),
 theIntegrator(&theTransientIntegrator), 
 theTest(theConvergenceTest),
 domainStamp(0),
 numSubLevels(num_SubLevels),
 numSubSteps(num_SubSteps)
{
  // first we set up the links needed by the elements in the 
  // aggregation
  theAnalysisModel->setLinks(the_Domain, theHandler);
  theConstraintHandler->setLinks(the_Domain, theModel, theTransientIntegrator);
  theDOF_Numberer->setLinks(theModel);
  theIntegrator->setLinks(theModel, theLinSOE, theTest);
  theAlgorithm->setLinks(theModel, theTransientIntegrator, theLinSOE, theTest);
  theSOE->setLinks(theModel);

  if (theTest != 0)
    theAlgorithm->setConvergenceTest(theTest);
  else
    theTest = theAlgorithm->getConvergenceTest();
  
}    

DirectIntegrationAnalysis::~DirectIntegrationAnalysis()
{
  // we don't invoke the destructors in case user switching
  // from a static to a direct integration analysis 
  // clearAll() must be invoked if user wishes to invoke destructor
}    

void
DirectIntegrationAnalysis::clearAll(void)
{
  // invoke the destructor on all the objects in the aggregation
  if (theAnalysisModel != 0)     
    delete theAnalysisModel;
  if (theConstraintHandler != 0) 
    delete theConstraintHandler;
  if (theDOF_Numberer != 0)      
    delete theDOF_Numberer;
  if (theIntegrator != 0) 
    delete theIntegrator;
  if (theAlgorithm != 0)  
    delete theAlgorithm;
  if (theSOE != 0)
    delete theSOE;
  if (theEigenSOE != 0)
    delete theEigenSOE;
  if (theTest != 0)
    delete theTest;


    theAnalysisModel =0;
    theConstraintHandler =0;
    theDOF_Numberer =0;
    theIntegrator =0;
    theAlgorithm =0;
    theSOE =0;
    theEigenSOE =0;
    theTest =0;
}    

#include <NodeIter.h>
#include <Node.h>

int 
DirectIntegrationAnalysis::initialize(void)
{
    Domain *the_Domain = this->getDomainPtr();

    // check if domain has undergone change
    int stamp = the_Domain->hasDomainChanged();
    if (stamp != domainStamp) {
      domainStamp = stamp;	
      if (this->domainChanged() < 0) {
	opserr << "DirectIntegrationAnalysis::initialize() - domainChanged() failed\n";
	return -1;
      }	
    }
    if (theIntegrator->initialize() < 0) {
	opserr << "DirectIntegrationAnalysis::initialize() - integrator initialize() failed\n";
	return -2;
    } else
      theIntegrator->commit();

    return 0;
}


int 
DirectIntegrationAnalysis::analyze(int numSteps, double dT, bool flush)
{
  int result = 0;

  for (int i=0; i<numSteps; i++) {
    result = this->analyzeStep(dT);
    if (result < 0) {
      if (numSubLevels != 0)
	result = this->analyzeSubLevel(1, dT);
      if (result < 0)
	return result;
    }
  }

  Domain *the_Domain = this->getDomainPtr();
  if (the_Domain != 0 && flush) {
    the_Domain->flushRecorders();
  }

  return result;
}

int 
DirectIntegrationAnalysis::analyzeStep(double dT)
{
  OPS_PROFILE_SCOPE("step");
  int result = 0;
  Domain *the_Domain = this->getDomainPtr();

  if (theAnalysisModel->analysisStep(dT) < 0) {
    opserr << "DirectIntegrationAnalysis::analyze() - the AnalysisModel failed";
    opserr << " at time " << the_Domain->getCurrentTime() << endln;
    { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
      the_Domain->revertToLastCommit(); }
    return -2;
  }
  
  // check if domain has undergone change
  int stamp = the_Domain->hasDomainChanged();
  if (stamp != domainStamp) {
    domainStamp = stamp;	
    // Ladruno: the one-time analysis setup (handle/number/setSize) runs INSIDE the
    // "step" bracket but outside newStep/solveCurrentStep/commit, so on a stalled
    // step the rollup showed the cost only as an unattributed remainder. Bracket it.
    OPS_PROFILE_SCOPE("domainChanged");
    if (this->domainChanged() < 0) {
      opserr << "DirectIntegrationAnalysis::analyze() - domainChanged() failed\n";
      return -1;
    }	
  }
  
  { OPS_PROFILE_SCOPE("newStep");
  if (theIntegrator->newStep(dT) < 0) {
    opserr << "DirectIntegrationAnalysis::analyze() - the Integrator failed";
    opserr << " at time " << the_Domain->getCurrentTime() << endln;
    { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
      the_Domain->revertToLastCommit(); }
    theIntegrator->revertToLastStep();
    return -2;
  }
  }

  { OPS_PROFILE_SCOPE("solveCurrentStep");
  result = theAlgorithm->solveCurrentStep();
  if (result < 0) {
    opserr << "DirectIntegrationAnalysis::analyze() - the Algorithm failed";
    opserr << " at time " << the_Domain->getCurrentTime() << endln;
    { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
      the_Domain->revertToLastCommit(); }
    theIntegrator->revertToLastStep();
    return -3;
  }
  }

  // AddingSensitivity:BEGIN ////////////////////////////////////
#ifdef _RELIABILITY

    if (theIntegrator->shouldComputeAtEachStep()) {
	
      result = theIntegrator->computeSensitivities();
      if (result < 0) {
	opserr << "DirectIntegrationAnalysis::analyze() - the SensitivityAlgorithm failed";
	opserr << " at time ";
	opserr << the_Domain->getCurrentTime() << endln;
	{ LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
	  the_Domain->revertToLastCommit(); }
	theIntegrator->revertToLastStep();
	return -5;
      }    
    }
#endif
  // AddingSensitivity:END //////////////////////////////////////
  
  { OPS_PROFILE_SCOPE("commit");
  result = theIntegrator->commit();
  if (result < 0) {
    opserr << "DirectIntegrationAnalysis::analyze() - ";
    opserr << "the Integrator failed to commit";
    opserr << " at time " << the_Domain->getCurrentTime() << endln;
    { LadrunoFailedStepRevertScope ladrunoFailedStep;   // Ladruno WP-278: a FAILED step
      the_Domain->revertToLastCommit(); }
    theIntegrator->revertToLastStep();
    return -4;
  }
  }

  // Ladruno P0#3: record the per-step series row (step/t/dt/iters) for this
  // committed step. dt is the integrator time step; getCommitTag() is monotonic
  // across the whole run (incremented by Domain::commit()).
  OPS_PROFILE_STEP(the_Domain->getCommitTag(), the_Domain->getCurrentTime(), dT,
                   theAlgorithm->getNumIterations());

  return result;
}

int
DirectIntegrationAnalysis::analyzeSubLevel(int level, double dT) {
  int result = 0;
  if (numSubSteps == 0)
    return -1;

  double stepDT = dT/(numSubSteps*1.);

  for (int i=0; i<numSubSteps; i++) {
    result = this->analyzeStep(stepDT);
    if (result < 0) {
      if (level == numSubLevels) {
	return result;
      } else {
	result = this->analyzeSubLevel(level+1, stepDT);
	if (result < 0)
	  return result;
      }
    }
  }
  return result;
}

int 
DirectIntegrationAnalysis::eigen(int numMode, bool generalized, bool findSmallest)
{
    if (theAnalysisModel == 0 || theEigenSOE == 0) {
      opserr << "WARNING DirectIntegrationAnalysis::eigen() - no EigenSOE has been set\n";
      return -1;
    }

    int result = 0;
    Domain *the_Domain = this->getDomainPtr();

    result = theAnalysisModel->eigenAnalysis(numMode, generalized, findSmallest);

    int stamp = the_Domain->hasDomainChanged();

    if (stamp != domainStamp) {
      domainStamp = stamp;
  
      result = this->domainChanged();
      
      if (result < 0) {
	     opserr << "DirectIntegrationAnalysis::eigen() - domainChanged failed";
	return -1;
      }	
    }


    //
    // zero A and M
    //
    theEigenSOE->zeroA();
    theEigenSOE->zeroM();

    //
    // form K
    //


    FE_EleIter &theEles = theAnalysisModel->getFEs();    
    FE_Element *elePtr;

    while((elePtr = theEles()) != 0) {
      elePtr->zeroTangent();
      elePtr->addKtToTang(1.0);
      if (theEigenSOE->addA(elePtr->getTangent(0), elePtr->getID()) < 0) {
	opserr << "WARNING DirectIntegrationAnalysis::eigen() -";
	opserr << " failed in addA for ID " << elePtr->getID();	    
	result = -2;
      }
    }

    //
    // if generalized is true, form M
    //

    if (generalized == true) {
      //      int result = 0;
      FE_EleIter &theEles2 = theAnalysisModel->getFEs();    
      while((elePtr = theEles2()) != 0) {
	// Ladruno WP-183: an FE_Element without an Element (Penalty/Lagrange
	// MP/SP/EQ, LadrunoContactFE) carries no mass. The constraint FEs'
	// getTangent ignores the integrator and returns the constraint
	// stiffness (alpha C^T C, alpha), which upstream added to M here.
	if (elePtr->getElement() == 0)
	    continue;
	elePtr->zeroTangent();
	elePtr->addMtoTang(1.0);
	if (theEigenSOE->addM(elePtr->getTangent(0), elePtr->getID()) < 0) {
	  opserr << "WARNING DirectIntegrationAnalysis::eigen() -";
	  opserr << " failed in addA for ID " << elePtr->getID();	    
	  result = -2;
	}
      }
      
      DOF_Group *dofPtr;
      DOF_GrpIter &theDofs = theAnalysisModel->getDOFs();    
      while((dofPtr = theDofs()) != 0) {
	dofPtr->zeroTangent();
	dofPtr->addMtoTang(1.0);
	if (theEigenSOE->addM(dofPtr->getTangent(0),dofPtr->getID()) < 0) {
	  opserr << "WARNING DirectIntegrationAnalysis::eigen() -";
	  opserr << " failed in addM for ID " << dofPtr->getID();	    
	  result = -3;
	}
      }
    }
    
    // 
    // solve for the eigen values & vectors
    //

    if (theEigenSOE->solve(numMode, generalized, findSmallest) < 0) {
	opserr << "WARNING DirectIntegrationAnalysis::eigen() - EigenSOE failed in solve()\n";
	return -4;
    }
	
    //
    // now set the eigenvalues and eigenvectors in the model
    //

    theAnalysisModel->setNumEigenvectors(numMode);
    Vector theEigenvalues(numMode);
    for (int i = 1; i <= numMode; i++) {
      theEigenvalues[i-1] = theEigenSOE->getEigenvalue(i);
      theAnalysisModel->setEigenvector(i, theEigenSOE->getEigenvector(i));
    }    
    theAnalysisModel->setEigenvalues(theEigenvalues);
  
    return 0;
}



int
DirectIntegrationAnalysis::domainChanged(void)
{
    Domain *the_Domain = this->getDomainPtr();
    int stamp = the_Domain->hasDomainChanged();
    domainStamp = stamp;

    // Ladruno WP-232g: clearAll, the integrator's and the algorithm's domainChanged() get
    // scopes too, so a mode-A MPM step's rebuild splits with no remainder (Newmark
    // re-reads every node here, W1). Scopes only: no call or return changes.
    { OPS_PROFILE_SCOPE("dc.clearAll");   // Ladruno WP-232g
    theAnalysisModel->clearAll();    
    theConstraintHandler->clearAll();
    }
    
    // now we invoke handle() on the constraint handler which
    // causes the creation of FE_Element and DOF_Group objects
    // and their addition to the AnalysisModel.
    // Ladruno (ADR-30): honor the handle() error contract (<0 = fatal). Upstream
    // ignored the return, so a handler that detects a bad constraint set (e.g. the
    // LadrunoProjectionHandler's chain/double-constraint/SP-on-slave diagnostics)
    // printed its error but the analysis ran on anyway. Additive: every handler
    // returns >=0 on success and <0 only on a genuine error.
    { OPS_PROFILE_SCOPE("dc.handle");
    if (theConstraintHandler->handle() < 0) {
        opserr << "DirectIntegrationAnalysis::domainChanged() - ConstraintHandler::handle() failed\n";
        return -1;
    }
    }

    // we now invoke number() on the numberer which causes
    // equation numbers to be assigned to all the DOFs in the
    // AnalysisModel.
    // Ladruno: the prime suspect for a multi-hour first-step stall under MPI —
    // ParallelNumberer gathers every rank's DOF graph onto P0 and merges them with
    // a linear ID::getLocation scan, so P0 works alone while the others block.
    { OPS_PROFILE_SCOPE("dc.numberDOF");
    theDOF_Numberer->numberDOF();
    }

    if (theConstraintHandler->doneNumberingDOF() < 0) {   // Ladruno (ADR-30): same contract
        opserr << "DirectIntegrationAnalysis::domainChanged() - ConstraintHandler::doneNumberingDOF() failed\n";
        return -1;
    }

    // we invoke setGraph() on the LinearSOE which
    // causes that object to determine its size
    { OPS_PROFILE_SCOPE("dc.setSize");
    // Ladruno (ADR-74 setSize investigation): attribute DOF-graph construction
    // separately from the SOE's own setSize — both live inside this bracket.
    Graph *theGraphPtr;
    { OPS_PROFILE_SCOPE("dc.s.graph");
    theGraphPtr = &theAnalysisModel->getDOFGraph();
    }
    Graph &theGraph = *theGraphPtr;

    int result = theSOE->setSize(theGraph);
    if (result < 0) {
	opserr << "DirectIntegrationAnalysis::handle() - ";
	opserr << "LinearSOE::setSize() failed";
	return -3;
    }	    

    if (theEigenSOE != 0) {
      result = theEigenSOE->setSize(theGraph);
      if (result < 0) {
	opserr << "DirectIntegrationAnalysis::handle() - ";
	opserr << "EigenSOE::setSize() failed";
	return -3;
      }	    
    }
    }

    theAnalysisModel->clearDOFGraph();

    // we invoke domainChange() on the integrator and algorithm
    // Ladruno (ADR-30): honor the integrator domainChanged() contract (<0 = fatal).
    // Upstream dropped this return, so a CentralDifferenceLadruno IC-compliance abort
    // (and every other domainChanged failure: out-of-memory, missing model/SOE) printed
    // its error but the analysis ran on anyway, defeating the -projectICs IC-safety gate.
    // Mirrors BasicAnalysisBuilder::domainChanged(), which already checks this. Additive:
    // a healthy integrator returns >=0, so this is a no-op except on a genuine failure.
    { OPS_PROFILE_SCOPE("dc.integrator");   // Ladruno WP-232g
    if (theIntegrator->domainChanged() < 0) {
        opserr << "DirectIntegrationAnalysis::domainChanged() - Integrator::domainChanged() failed\n";
        return -1;
    }
    }
    { OPS_PROFILE_SCOPE("dc.algorithm");   // Ladruno WP-232g
    theAlgorithm->domainChanged();
    }

    return 0;
}

int 
DirectIntegrationAnalysis::setNumberer(DOF_Numberer &theNewNumberer) 
{
    // invoke the destructor on the old one
    if (theDOF_Numberer != 0)
	delete theDOF_Numberer;

    // first set the links needed by the Algorithm
    theDOF_Numberer = &theNewNumberer;
    theDOF_Numberer->setLinks(*theAnalysisModel);

    // invoke domainChanged() either indirectly or directly
    domainStamp = 0;
    return 0;
}



int 
DirectIntegrationAnalysis::setAlgorithm(EquiSolnAlgo &theNewAlgorithm) 
{
  // invoke the destructor on the old one
  if (theAlgorithm != 0)
    delete theAlgorithm;
  
  // first set the links needed by the Algorithm
  theAlgorithm = &theNewAlgorithm;

  if (theAnalysisModel != 0 && theIntegrator != 0 && theSOE != 0)
    theAlgorithm->setLinks(*theAnalysisModel, *theIntegrator, *theSOE, theTest);
  // invoke domainChanged() either indirectly or directly
  // domainStamp = 0;
  // Ladruno (ADR-30): honor the domainChanged() error contract on the setter path too
  // (mirrors the main domainChanged() guards) so an IC-compliance / setup abort raised by
  // a mid-session algorithm swap is not silently dropped.
  if (domainStamp != 0)
    if (theAlgorithm->domainChanged() < 0) {
      opserr << "DirectIntegrationAnalysis::setAlgorithm() - Algorithm::domainChanged() failed\n";
      return -1;
    }

  return 0;
}


int
DirectIntegrationAnalysis::setIntegrator(TransientIntegrator &theNewIntegrator)
{
  // invoke the destructor on the old one
  if (theIntegrator != 0) {
      delete theIntegrator;
  }
  // set the links needed by the other objects in the aggregation
  Domain *the_Domain = this->getDomainPtr();
  theIntegrator = &theNewIntegrator;
  theIntegrator->setLinks(*theAnalysisModel, *theSOE, theTest);
  theConstraintHandler->setLinks(*the_Domain, *theAnalysisModel, *theIntegrator);
  theAlgorithm->setLinks(*theAnalysisModel, *theIntegrator, *theSOE, theTest);

  // cause domainChanged to be invoked on next analyze
  //  domainStamp = 0;
  // Ladruno (ADR-30): honor the domainChanged() error contract on the setter path too —
  // a CentralDifferenceLadruno IC-compliance abort on a mid-session integrator swap must
  // not be silently swallowed.
  if (domainStamp != 0)
    if (theIntegrator->domainChanged() < 0) {
      opserr << "DirectIntegrationAnalysis::setIntegrator() - Integrator::domainChanged() failed\n";
      return -1;
    }

  return 0;
}
int 
DirectIntegrationAnalysis::setLinearSOE(LinearSOE &theNewSOE)
{
  // invoke the destructor on the old one
  if (theSOE != 0)
    delete theSOE;

  // set the links needed by the other objects in the aggregation
  theSOE = &theNewSOE;
  theIntegrator->setLinks(*theAnalysisModel,*theSOE, theTest);
  theAlgorithm->setLinks(*theAnalysisModel, *theIntegrator, *theSOE, theTest);
  theSOE->setLinks(*theAnalysisModel);
  
  if (theEigenSOE != 0) 
    theEigenSOE->setLinearSOE(*theSOE);
  
  // cause domainChanged to be invoked on next analyze
  domainStamp = 0;
  
  return 0;
}

int 
DirectIntegrationAnalysis::setEigenSOE(EigenSOE &theNewSOE)
{
  // LADRUNO: object identity, not classTag, defines ownership. Two separately
  // configured SOEs of the same family are distinct objects and the new one
  // must replace the analysis-owned instance.
  if (theEigenSOE != 0 && theEigenSOE != &theNewSOE) {
    delete theEigenSOE;
    theEigenSOE = 0;
  }

  if (theEigenSOE == 0) {
    theEigenSOE = &theNewSOE;
    theEigenSOE->setLinks(*theAnalysisModel);
    theEigenSOE->setLinearSOE(*theSOE);

    /*
    if (domainStamp != 0) {
      Graph &theGraph = theAnalysisModel->getDOFGraph();
      theEigenSOE->setSize(theGraph);
    }
    */
    domainStamp = 0;
  }
 
  return 0;
}

int 
DirectIntegrationAnalysis::setConvergenceTest(ConvergenceTest &theNewTest)
{
  // invoke the destructor on the old one
  if (theTest != 0)
    delete theTest;
  
  // set the links needed by the other objects in the aggregation
  theTest = &theNewTest;

  if (theIntegrator != 0)
    theIntegrator->setLinks(*theAnalysisModel, *theSOE, theTest);

  if (theAlgorithm != 0)
    theAlgorithm->setConvergenceTest(theTest);
  
  return 0;
}


int
DirectIntegrationAnalysis::checkDomainChange(void)
{
  Domain *the_Domain = this->getDomainPtr();

  // check if domain has undergone change
  int stamp = the_Domain->hasDomainChanged();
  if (stamp != domainStamp) {
    domainStamp = stamp;	
    if (this->domainChanged() < 0) {
      opserr << "DirectIntegrationAnalysis::initialize() - domainChanged() failed\n";
      return -1;
    }	
  }

  return 0;
}


EquiSolnAlgo *
DirectIntegrationAnalysis::getAlgorithm(void)
{
  return theAlgorithm;
}

AnalysisModel *
DirectIntegrationAnalysis::getModel(void)
{
  return theAnalysisModel;
}


TransientIntegrator *
DirectIntegrationAnalysis::getIntegrator(void)
{
  return theIntegrator;
}

ConvergenceTest *
DirectIntegrationAnalysis::getConvergenceTest(void)
{
  return theTest;
}



