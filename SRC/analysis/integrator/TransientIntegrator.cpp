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
                                                                        
// $Revision: 1.8 $
// $Date: 2007-04-02 23:42:26 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/TransientIntegrator.cpp,v $
                                                                        
                                                                        
// File: ~/analysis/integrator/TransientIntegrator.C
// 
// Written: fmk 
// Created: Tue Sept 17 15:54:47: 1996
// Revision: A
//
// Description: This file contains the class definition for TransientIntegrator.
// TransientIntegrator is an algorithmic class for setting up the finite element
// equations for a static analysis and for Incrementing the nodal displacements
// with the values in the soln vector to the LinearSOE object. 
//
// What: "@(#) TransientIntegrator.C, revA"

#include <TransientIntegrator.h>
#include <FE_Element.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Vector.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <DOF_GrpIter.h>
#include <Element.h>                  // Ladruno P3: getClassTag() on the assembled element
#include <profiler/ProfilerMacros.h>  // Ladruno P3: deep per-element-type timing
#include <LadrunoThreadedAssembly.h>   // Ladruno WP-192: threaded tangent loop
#include <LadrunoFastScatter.h>        // Ladruno WP-260f2: Contract #4 mapped scatter

TransientIntegrator::TransientIntegrator(int clasTag)
:IncrementalIntegrator(clasTag)
{

}

TransientIntegrator::~TransientIntegrator()
{

}

int 
TransientIntegrator::formTangent(int statFlag, double iFact, double cFact)
{
  iFactor = iFact;
  cFactor = cFact;
  return this->formTangent(statFlag);
}

int 
TransientIntegrator::formTangent(int statFlag)
{
    int result = 0;
    statusFlag = statFlag;

    LinearSOE *theLinSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();
    if (theLinSOE == 0 || theModel == 0) {
	opserr << "WARNING TransientIntegrator::formTangent() ";
	opserr << "no LinearSOE or AnalysisModel has been set\n";
	return -1;
    }
    
    // the loops to form and add the tangents are broken into two for 
    // efficiency when performing parallel computations
    
    theLinSOE->zeroA();

    // do modal damping
    bool inclModalMatrix=theModel->inclModalDampingMatrix();
    if (inclModalMatrix == true) {
      const Vector *modalValues = theModel->getModalDampingFactors();
      if (modalValues != 0) {
	this->addModalDampingMatrix(modalValues);
      }
    }


    // loop through the DOF_Groups and add the unbalance
    // Ladruno ADR-77 T0: this loop carries the NODAL mass/damping into A and exists
    // ONLY on the transient path (IncrementalIntegrator::formTangent has no DOF_Group
    // loop at all). It is not element-keyed, so it gets a coarse scope rather than the
    // deep per-classTag treatment the element loop below gets — without it the step
    // anatomy silently attributes nodal-mass time to "the rest of formTangent".
    {
    OPS_PROFILE_SCOPE("dof.tangent");   // Ladruno ADR-77 T0
    DOF_GrpIter &theDOFs = theModel->getDOFs();
    DOF_Group *dofPtr;

    while ((dofPtr = theDOFs()) != 0) {
	if (theLinSOE->addA(dofPtr->getTangent(this),dofPtr->getID()) <0) {
	    opserr << "TransientIntegrator::formTangent() - failed to addA:dof\n";
	    result = -1;
	}
    }
    }

    // loop through the FE_Elements getting them to add the tangent
    // Ladruno P3: deep per-element-type tangent timing (transient path; the DOF_Group
    // mass/damping loop above is not element-keyed and is left untimed here).
    OPS_PROFILE_SCOPE_DEEP_NAMED(_ops_elemTan, "elem.tangent");

    // Ladruno WP-192: threaded tangent loop (bit-identical to the loop below).
    {
      int ladrunoRes = 0;
      if (ladrunoThreadedFELoop(theModel, theLinSOE, this, LADRUNO_FE_TANGENT, -2,
                                "TransientIntegrator::formTangent() - failed to addA:ele;", ladrunoRes))
        return (ladrunoRes != 0) ? ladrunoRes : result;
    }

    // Ladruno WP-260f2 (Contract #4): mapped serial scatter when supported and enabled.
    if (const LadrunoFastScatterPlan *scatterPlan = ladrunoGetFastScatterPlan(theModel, theLinSOE)) {
      const std::size_t nFE = scatterPlan->fes.size();
      for (std::size_t idx = 0; idx < nFE; ++idx) {
	FE_Element *elePtr = scatterPlan->fes[idx];
	const Matrix *eleTangent;
	{
	    OPS_PROFILE_FE_ELEM_SCOPE(_ops_elemTan, elePtr);   // Ladruno P3
	    eleTangent = &(elePtr->getTangent(this));
	}
	int mapNr = 0;
	const int32_t *map = scatterPlan->mapFor(idx, mapNr);
	int addRes = 0;
	if (map != 0 && mapNr > 0 &&
	    eleTangent->noRows() == mapNr && eleTangent->noCols() == mapNr) {
	    const double *mPtr = &const_cast<Matrix *>(eleTangent)->operator()(0, 0);
	    addRes = theLinSOE->addAMapped(mPtr, mapNr, map, 1.0);
	} else {
	    addRes = theLinSOE->addA(*eleTangent, elePtr->getID());
	}
	if (addRes < 0) {
	    opserr << "TransientIntegrator::formTangent() - failed to addA:ele\n";
	    result = -2;
	}
      }
      return result;
    }

    FE_EleIter &theEles2 = theModel->getFEs();
    FE_Element *elePtr;
    while((elePtr = theEles2()) != 0)     {
	const Matrix *eleTangent;
	{
	    OPS_PROFILE_FE_ELEM_SCOPE(_ops_elemTan, elePtr);   // Ladruno P3
	    eleTangent = &(elePtr->getTangent(this));
	}
	if (theLinSOE->addA(*eleTangent, elePtr->getID()) < 0) {
	    opserr << "TransientIntegrator::formTangent() - failed to addA:ele\n";
	    result = -2;
	}
    }
    return result;
}


    
int
TransientIntegrator::formUnbalance(void) {
    LinearSOE *theLinSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();

    if (theModel == 0 || theLinSOE == 0) {
 	opserr << "WARNING IncrementalIntegrator::formUnbalance -";
	opserr << " no AnalysisModel or LinearSOE has been set\n";
	return -1;
    }
    
    theLinSOE->zeroB();

    // do modal damping
    const Vector *modalValues = theModel->getModalDampingFactors();
    if (modalValues != 0) {
      this->addModalDampingForce(modalValues);
    }

    if (this->formElementResidual() < 0) {
	opserr << "WARNING IncrementalIntegrator::formUnbalance ";
	opserr << " - this->formElementResidual failed\n";
	return -1;
    }

    if (this->formNodalUnbalance() < 0) {
	opserr << "WARNING IncrementalIntegrator::formUnbalance ";
	opserr << " - this->formNodalUnbalance failed\n";
	return -2;
    }    

    return 0;
}
    
int
TransientIntegrator::formEleResidual(FE_Element *theEle)
{
  theEle->zeroResidual();
  theEle->addRIncInertiaToResidual();
  return 0;
}    

int
TransientIntegrator::formNodUnbalance(DOF_Group *theDof)
{
  theDof->zeroUnbalance();
  theDof->addPIncInertiaToUnbalance();
  return 0;
}    



