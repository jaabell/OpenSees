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
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/integrator/IncrementalIntegrator.cpp,v $
                                                                        
// Written: fmk 
// Created: 11/96
// Revision: A
//
// Description: This file contains the implementation of IncrementalIntegrator.
//
// What: "@(#) IncrementalIntegrator.C, revA"

#include <IncrementalIntegrator.h>
#include <FE_Element.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <Vector.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <DOF_GrpIter.h>
#include <EigenSOE.h>
#include <cmath>
#include <Element.h>                  // Ladruno P3: getClassTag() on the assembled element
#include <profiler/ProfilerMacros.h>  // Ladruno P3: deep per-element-type timing
#include <LadrunoEnergyChannels.h>    // Ladruno ADR-69 P2: modal-damping energy channel
#include <LadrunoThreadedAssembly.h>   // Ladruno WP-192: threaded tangent / residual loops
#include <LadrunoFastScatter.h>        // Ladruno WP-260f2: Contract #4 mapped scatter

IncrementalIntegrator::IncrementalIntegrator(int clasTag)
:Integrator(clasTag),
 statusFlag(CURRENT_TANGENT), theEigenSOE(0), 
 eigenVectors(0), eigenValues(0), dampingForces(0),isDiagonal(false),diagMass(0),
 mV(0),tmpV1(0),tmpV2(0),
 theSOE(0), theAnalysisModel(0), theTest(0)
{
  
}

IncrementalIntegrator::~IncrementalIntegrator()
{
  if (eigenValues != 0)
    delete eigenValues;
  if (eigenVectors != 0)
    delete [] eigenVectors;
  if (dampingForces != 0)
    delete dampingForces;
  if (mV != 0)
    delete mV;
  if (tmpV1 != 0)
    delete tmpV1;
  if (tmpV2 != 0)
    delete tmpV2;
}

void
IncrementalIntegrator::setLinks(AnalysisModel &theModel, LinearSOE &theLinSOE, ConvergenceTest *theConvergenceTest)
{
    theAnalysisModel = &theModel;
    theSOE = &theLinSOE;
    theTest = theConvergenceTest;
    ladrunoModalColWarned = false;   // Ladruno WP-304: warn once per analysis
}


void
IncrementalIntegrator::setEigenSOE(EigenSOE *theEigSOE) {
  theEigenSOE = theEigSOE;
}

int 
IncrementalIntegrator::formTangent(int statFlag)
{
    int result = 0;
    statusFlag = statFlag;

    if (theAnalysisModel == 0 || theSOE == 0) {
	opserr << "WARNING IncrementalIntegrator::formTangent() -";
	opserr << " no AnalysisModel or LinearSOE have been set\n";
	return -1;
    }

    // zero the A matrix of the linearSOE
    theSOE->zeroA();

    // the loops to form and add the tangents are broken into two for
    // efficiency when performing parallel computations - CHANGE

    // Ladruno P3: deep per-element-type tangent timing. The named scope times the
    // whole loop and hosts the elem_by_type buckets; OPS_PROFILE_FE_ELEM_SCOPE
    // times each element's getTangent and folds it into its classTag bucket. Both
    // are inert (no clock reads, no getElement() call) unless the deep gate is on.
    OPS_PROFILE_SCOPE_DEEP_NAMED(_ops_elemTan, "elem.tangent");

    // Ladruno WP-192: the threaded loop (chunked compute, ordered serial
    // scatter: bit-identical to the loop below). false = run the loop below.
    if (ladrunoThreadedFELoop(theAnalysisModel, theSOE, this, LADRUNO_FE_TANGENT, -3,
                              "WARNING IncrementalIntegrator::formTangent -", result))
        return result;

    // Ladruno WP-260f2 (Contract #4): mapped serial scatter when supported and enabled.
    if (const LadrunoFastScatterPlan *scatterPlan = ladrunoGetFastScatterPlan(theAnalysisModel, theSOE)) {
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
	    addRes = theSOE->addAMapped(mPtr, mapNr, map, 1.0);
	} else {
	    addRes = theSOE->addA(*eleTangent, elePtr->getID());
	}
	if (addRes < 0) {
	    opserr << "WARNING IncrementalIntegrator::formTangent -";
	    opserr << " failed in addA for ID " << elePtr->getID();
	    result = -3;
	}
      }
      return result;
    }

    // loop through the FE_Elements adding their contributions to the tangent
    FE_Element *elePtr;
    FE_EleIter &theEles2 = theAnalysisModel->getFEs();
    while((elePtr = theEles2()) != 0) {
	const Matrix *eleTangent;
	{
	    OPS_PROFILE_FE_ELEM_SCOPE(_ops_elemTan, elePtr);   // Ladruno P3
	    eleTangent = &(elePtr->getTangent(this));
	}
	if (theSOE->addA(*eleTangent, elePtr->getID()) < 0) {
	    opserr << "WARNING IncrementalIntegrator::formTangent -";
	    opserr << " failed in addA for ID " << elePtr->getID();
	    result = -3;
	}
    }

    return result;
}

int 
IncrementalIntegrator::formTangent(int statFlag, double iFact, double cFact)
{
    iFactor = iFact;
    cFactor = cFact;
    return this->formTangent(statFlag);
}

int
IncrementalIntegrator::formIndependentSensitivityLHS(int statFlag)
{
    return this->formTangent(statFlag);
}

int 
IncrementalIntegrator::formUnbalance(void)
{
    if (theAnalysisModel == 0 || theSOE == 0) {
	opserr << "WARNING IncrementalIntegrator::formUnbalance -";
	opserr << " no AnalysisModel or LinearSOE has been set\n";
	return -1;
    }
    
    theSOE->zeroB();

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
IncrementalIntegrator::getLastResponse(Vector &result, const ID &id)
{
  
    if (theSOE == 0) {
	opserr << "WARNING IncrementalIntegrator::getLastResponse() -";
	opserr << "no LineaerSOE object associated with this object\n";	
	return -1;
    }

    int res = 0; 
    int size = theSOE->getNumEqn() -1;
    const Vector &X = theSOE->getX();
    for (int i=0; i<id.Size(); i++) {
	int loc = id(i);
	if (loc < 0 )
	  result(i) = 0.0;
	else if (loc <= size) {
	  result(i) = X(loc);	
	}
	else {
	    opserr << "WARNING IncrementalIntegrator::getLastResponse() -";
	    opserr << "location " << loc << "in ID outside bounds ";
	    opserr << size << "\n";	
	    res = -2;
	}
    }	    
    return res;
}


int
IncrementalIntegrator::newStep(double deltaT)
{
  return 0;
}


int
IncrementalIntegrator::initialize(void)
{
  return 0;
}

int
IncrementalIntegrator::commit(void)
{
    if (theAnalysisModel == 0) {
	opserr << "WARNING IncrementalIntegrator::commit() -";
	opserr << "no AnalysisModel object associated with this object\n";
	return -1;
    }

    // Ladruno ADR-69 P2: publish the modal-damping dissipation of the step
    // being committed. mdRate was captured at the last (converged)
    // formUnbalance iterate; integrate over the domain-time delta (same
    // trapezoid machinery as the Lysmer/ASD commitState publishers) and
    // publish BEFORE commitDomain() so recorders reading the registry inside
    // see this step's total. The first valid commit only seeds the clock/
    // rate (the step's start time predates the first modal formUnbalance
    // and is unknowable here) and DECLARES the channel - the recorder fixes
    // its columns at the first record, which happens inside this same
    // commitDomain(). COVERAGE: integrators that override commit() without
    // chaining to this base (HHT family, *_TP explicit) do not publish -
    // their modal dissipation stays in RES (documented gap, ADR-69 P2); the
    // canonical modal-damping pairing (Newmark) uses this base commit.
    if (mdRateValid) {
	Ladruno::EnergyChannelRegistry::instance().declare(
	    Ladruno::EnergyChannelRegistry::MODAL_WORK);
	const double tNow = theAnalysisModel->getCurrentDomainTime();
	if (mdSeeded) {
	    const double dt = tNow - mdLastTime;
	    if (dt > 0.0) {
		Ladruno::EnergyChannelRegistry::instance().addEnergy(
		    Ladruno::EnergyChannelRegistry::MODAL_WORK,
		    0.5 * (mdPrevRate + mdRate) * dt);
	    }
	}
	mdSeeded = true;
	mdPrevRate = mdRate;
	mdLastTime = tNow;
	mdRateValid = false;
    }

    return theAnalysisModel->commitDomain();
}


int
IncrementalIntegrator::revertToLastStep(void) 
{
  return 0;
}   

int
IncrementalIntegrator::revertToStart()
{
  opserr << "ERROR: revertToStart() method not yet implemented " << endln
	 << " for the chosen type of integrator. " << endln;
  
  return 0;
}    

LinearSOE *
IncrementalIntegrator::getLinearSOE(void) const
{
    return theSOE;
}   

ConvergenceTest *
IncrementalIntegrator::getConvergenceTest(void) const
{
    return theTest;
}   

AnalysisModel *
IncrementalIntegrator::getAnalysisModel(void) const
{
    return theAnalysisModel;
}

int 
IncrementalIntegrator::formNodalUnbalance(void)
{
    // loop through the DOF_Groups and add the unbalance
    // Ladruno ADR-77 T0: the nodal side of the residual (inertia/damping forces and
    // nodal loads). Mirrors "dof.tangent" in TransientIntegrator::formTangent; both
    // DOF_Group loops were untimed, so the five-loop transient anatomy could not be
    // closed from the element scopes alone.
    OPS_PROFILE_SCOPE("dof.residual");   // Ladruno ADR-77 T0

    DOF_GrpIter &theDOFs = theAnalysisModel->getDOFs();
    DOF_Group *dofPtr;
    int res = 0;

    while ((dofPtr = theDOFs()) != 0) {
      //      opserr << "NODPTR: " << dofPtr->getUnbalance(this);

	if (theSOE->addB(dofPtr->getUnbalance(this),dofPtr->getID()) <0) {
	    opserr << "WARNING IncrementalIntegrator::formNodalUnbalance -";
	    opserr << " failed in addB for ID " << dofPtr->getID();
	    res = -2;
	}
    }
	
    return res;
}

int 
IncrementalIntegrator::formElementResidual(void)
{
    // loop through the FE_Elements and add the residual
    FE_Element *elePtr;

    int res = 0;

    // Ladruno P3: deep per-element-type residual timing (mirrors formTangent).
    OPS_PROFILE_SCOPE_DEEP_NAMED(_ops_elemRes, "elem.residual");

    // Ladruno WP-192: threaded residual loop (bit-identical to the loop below).
    if (ladrunoThreadedFELoop(theAnalysisModel, theSOE, this, LADRUNO_FE_RESIDUAL, -2,
                              "WARNING IncrementalIntegrator::formElementResidual -", res))
        return res;

    FE_EleIter &theEles2 = theAnalysisModel->getFEs();
    while((elePtr = theEles2()) != 0) {

	const Vector *eleResidual;
	{
	    OPS_PROFILE_FE_ELEM_SCOPE(_ops_elemRes, elePtr);   // Ladruno P3
	    eleResidual = &(elePtr->getResidual(this));
	}
	if (theSOE->addB(*eleResidual, elePtr->getID()) <0) {
	    opserr << "WARNING IncrementalIntegrator::formElementResidual -";
	    opserr << " failed in addB for ID " << elePtr->getID();
	    res = -2;
	}
    }

    return res;
}

/*
int
IncrementalIntegrator::setModalDampingFactors(const Vector &factors)
{
  if (modalDampingValues != 0)
    delete modalDampingValues;

  modalDampingValues = new Vector(factors);
  if (modalDampingValues == 0 || modalDampingValues->Size() == 0) {
    opserr << "IncrementalIntegrator::setModalDampingFactors(const Vector &factors) - Vector of size 0, out of memory!";
    return -1;
  }
  return 0;
}
*/

 /*
int 
IncrementalIntegrator::addModalDampingForce(const Vector *modalDampingValues)
{
  int res = 0;
  
  if (modalDampingValues == 0)
    return 0;

  int numModes = modalDampingValues->Size();
  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  
  if (eigenvalues.Size() < numModes) 
    numModes = eigenvalues.Size();

  Vector dampingForces(theSOE->getNumEqn());

  dampingForces.Zero();

  for (int i=0; i<numModes; i++) {

    DOF_GrpIter &theDOFs1 = theAnalysisModel->getDOFs();
    DOF_Group *dofPtr;
    double beta = 0.0;
    double eigenvalue = eigenvalues(i); // theEigenSOE->getEigenvalue(i+1);
    double wn = 0.;
    if (eigenvalue > 0)
      wn = sqrt(eigenvalue);

    while ((dofPtr = theDOFs1()) != 0) { 
      beta += dofPtr->getDampingBetaFactor(i, (*modalDampingValues)(i), wn);
    }

    DOF_GrpIter &theDOFs2 = theAnalysisModel->getDOFs();
    while ((dofPtr = theDOFs2()) != 0) { 
      if (theSOE->addB(dofPtr->getDampingBetaForce(i, beta),dofPtr->getID()) <0) {
	opserr << "WARNING IncrementalIntegrator::failed in dofPtr";
	res = -1;
      }    
    }
  }

  return res;
}
 */

/*int 
IncrementalIntegrator::addModalDampingForce(void)
{
  int res = 0;
  
  if (modalDampingValues == 0)
    return 0;

  int numModes = modalDampingValues->Size();

  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  int numEigen = eigenvalues.Size();

  if (numEigen < numModes) 
    numModes = numEigen;

  int numDOF = theSOE->getNumEqn();

  if (eigenValues == 0 || *eigenValues != eigenvalues) {
    if (eigenValues != 0)
      delete eigenValues;
    if (eigenVectors != 0)
      delete [] eigenVectors;
    if (dampingForces != 0)
      delete dampingForces;
    if (mV != 0)
      delete mV;
    if (tmpV1 != 0)
      delete tmpV1;
    if (tmpV2 != 0)
      delete tmpV2;
    
    eigenValues = new Vector(eigenvalues);
    dampingForces = new Vector(numDOF);
    eigenVectors = new double[numDOF*numModes];
    mV = new Vector(numDOF);
    tmpV1 = new Vector(numDOF);
    tmpV2 = new Vector(numDOF);
    
    DOF_GrpIter &theDOFs2 = theAnalysisModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs2()) != 0) { 
      const Matrix &dofEigenvectors =dofPtr->getEigenvectors();
      const ID &dofID = dofPtr->getID();
      for (int j=0; j<numModes; j++) {
	for (int i=0; i<dofID.Size(); i++) {
	  int id = dofID(i);
	  if (id >= 0) 
	    eigenVectors[j*numDOF + id] = dofEigenvectors(i,j);
	}
      }
    }
  }

  dampingForces->Zero();


  this->doMv(this->getVel(), *mV);

  for (int i=0; i<numModes; i++) {
    double eigenvalue = (*eigenValues)(i);
    if (eigenvalue > 0) {
      double wn = sqrt(eigenvalue);
      double *eigenVectorI = &eigenVectors[numDOF*i];
      double beta = 0.0;
	for (int j=0; j<numDOF; j++) {
	  double eij = eigenVectorI[j];
	  (*tmpV1)(j) = eij;
	  beta += eij * (*mV)(j);
	}
      beta = -2.0 * (*modalDampingValues)(i) * wn * beta;
      opserr << i << " " << beta << endln;
      *tmpV1 *= beta;
      this->doMv(*tmpV1, *tmpV2);      
      
      *dampingForces += *tmpV2;
      opserr << *dampingForces;
    }
  }
  theSOE->setB(*dampingForces);

  return res;
}
 */


int 
IncrementalIntegrator::setupModal(const Vector *modalDampingValues)
{
  int numModes = modalDampingValues->Size();

  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  int numEigen = eigenvalues.Size();

  if (numEigen < numModes) 
    numModes = numEigen;

  int numDOF = theSOE->getNumEqn();

  if (eigenValues == 0 || *eigenValues != eigenvalues) {
    if (eigenValues != 0)
      delete eigenValues;
    if (eigenVectors != 0)
      delete [] eigenVectors;
    if (dampingForces != 0)
      delete dampingForces;
    if (mV != 0)
      delete mV;
    if (tmpV1 != 0)
      delete tmpV1;
    if (tmpV2 != 0)
      delete tmpV2;
    
    eigenValues = new Vector(eigenvalues);
    dampingForces = new Vector(numDOF);
    eigenVectors = new double[numDOF*numModes];
    mV = new Vector(numDOF);
    tmpV1 = new Vector(numDOF);
    tmpV2 = new Vector(numDOF);

    DOF_GrpIter &theDOFs2 = theAnalysisModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs2()) != 0) { 
      const Matrix &dofEigenvectors =dofPtr->getEigenvectors();
      const ID &dofID = dofPtr->getID();
      for (int j=0; j<numModes; j++) {
	for (int i=0; i<dofID.Size(); i++) {
	  int id = dofID(i);
	  if (id >= 0) 
	    eigenVectors[j*numDOF + id] = dofEigenvectors(i,j);
	}
      }
    }

    double *eigenVectors2 = new double[numDOF*numModes];

    for (int i=0; i<numModes; i++) {
      double *eigenVectorI = &eigenVectors[numDOF*i];    
      double *mEigenVectorI = &eigenVectors2[numDOF*i];    
      Vector v1(eigenVectorI,numDOF);
      Vector v2(mEigenVectorI,numDOF);
      this->doMv(v1, v2);    
    }
    if (eigenVectors != 0)
      delete [] eigenVectors;
    eigenVectors = eigenVectors2;
  }

  return 0;
}


int 
IncrementalIntegrator::addModalDampingForce(const Vector *modalDampingValues)
{
  int res = 0;
  
  if (modalDampingValues == 0)
    return 0;

  int numModes = modalDampingValues->Size();

  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  int numEigen = eigenvalues.Size();

  if (numEigen < numModes) {
    numModes = numEigen;
    opserr << "WARNING: HAving to reset numModes to : " << numModes << "as not enough eigenvalues. NOTE if 0 you have done something to require new analysis or have not issued eigen command\n";
  }

  int numDOF = theSOE->getNumEqn();

  if (eigenValues == 0 || *eigenValues != eigenvalues) {
    this->setupModal(modalDampingValues);
  }

  const Vector &vel = this->getVel();

  dampingForces->Zero();

  bool anyModeActive = false;   // Ladruno ADR-69 P2

  for (int i=0; i<numModes; i++) {

    double eigenvalue = (*eigenValues)(i);
    double modalDampingValue = (*modalDampingValues)(i);
    if (eigenvalue > 0 && modalDampingValue != 0.0) {
      double wn = sqrt(eigenvalue);

      double *eigenVectorI = &eigenVectors[numDOF*i];
      double beta = 0.0;

      for (int j=0; j<numDOF; j++) {
	double eij = eigenVectorI[j];
	if (eij != 0) {
	  beta += eij * vel(j);
	}
      }

      beta = -2.0 * modalDampingValue * wn * beta;

      for (int j=0; j<numDOF; j++) {
	double eij = eigenVectorI[j];
	if (eij != 0)
	  (*dampingForces)(j) += beta * eij;
      }

      anyModeActive = true;   // Ladruno ADR-69 P2
    }
  }

  theSOE->setB(*dampingForces);

  // Ladruno ADR-69 P2: capture the modal dissipation rate at this iterate.
  // dampingForces = -C_modal*v, so the dissipation power is -(F . v) =
  // v'C_modal v >= 0. OVERWRITE, never accumulate - this runs once per
  // equilibrium iteration and only the last (converged) iterate of the step
  // must survive to commit(), where it is trapezoid-integrated + published.
  if (anyModeActive) {
    double p = 0.0;
    for (int j=0; j<numDOF; j++)
      p -= (*dampingForces)(j) * vel(j);
    mdRate = p;
    mdRateValid = true;
  }

  return res;
}


int
IncrementalIntegrator::addModalDampingMatrix(const Vector *modalDampingValues) {
  int res = 0;
  //    return 0;

  if (modalDampingValues == 0)
    return 0;

  double cFactor=this->getCFactor();
  if (cFactor == 0)
    return 0;

  int numModes = modalDampingValues->Size();

  const Vector &eigenvalues = theAnalysisModel->getEigenvalues();
  int numEigen = eigenvalues.Size();

  if (numEigen < numModes) 
    numModes = numEigen;

  int numDOF = theSOE->getNumEqn();

  if (eigenValues == 0 || *eigenValues != eigenvalues) {
    this->setupModal(modalDampingValues);
  }

  for (int dof = 0; dof<numDOF; dof++) {
    dampingForces->Zero();
    bool zeroCol = true;

    for (int i=0; i<numModes; i++) {

      double eigenvalue = (*eigenValues)(i);
      double modalDampingValue = (*modalDampingValues)(i);      
      if (eigenvalue > 0 && modalDampingValue != 0.0) {
	double wn = sqrt(eigenvalue);
	double *eigenVectorI = &eigenVectors[numDOF*i];
	double ei_dof = eigenVectors[numDOF*i+dof];
	
	if (ei_dof != 0.0) {
	  zeroCol = false;
	
	  double beta = 2.0 * modalDampingValue * wn * ei_dof * cFactor;
	  
	  for (int j=0; j<numDOF; j++) {
	    double eij = eigenVectorI[j];
	    if (eij != 0)
	      (*dampingForces)(j) += beta * eij;
	  }
	}
      }
    }
    
    // Ladruno WP-304: LinearSOE::addColA() returns -1 unless the SOE
    // overrides it (only BandGen, BandSPD, FullGen and ProfileSPD do). The
    // sparse systems (UmfPack, SparseGEN/SYM, Mumps, Pardiso, ...) dropped
    // the modal C columns silently. Warn once per analysis and stop building
    // columns nobody will take; the damping forces still enter the residual
    // (addModalDampingForce), so only the Newton tangent lacks the O(zeta)
    // term. The analysis is not failed.
    if (zeroCol == false) {
      if (theSOE->addColA(*dampingForces, dof, 1.0) < 0) {
        if (!ladrunoModalColWarned) {
          ladrunoModalColWarned = true;
          opserr << "WARNING: modalDamping - the linear system of equations does not support adding the "
                 << "modal damping matrix to the tangent (addColA); the modal damping forces are still "
                 << "applied in the residual, so results are unaffected, but convergence may need extra "
                 << "iterations. Use a band, profile or full system (e.g. BandGeneral, ProfileSPD) to "
                 << "include it in the tangent, or modalDampingQ to omit it.\n";
        }
        break;
      }
    }

  }
  return res;
}


const Vector &
IncrementalIntegrator::getVel(void) {
  opserr << "IncrementalIntegrator::getVel() - not implemented for this integrator\n";
  return theSOE->getX();
}

int 
IncrementalIntegrator::doMv(const Vector &v, Vector &res) {

  int n = v.Size();
  if (isDiagonal == true) {
    for (int i=0; i<n; i++)
      res[i] = diagMass[i]*v[i];
    return 0;
  }

  res.Zero();

  // loop over the FE_Elements
  FE_Element *elePtr;
  FE_EleIter &theEles = theAnalysisModel->getFEs();    
  while((elePtr = theEles()) != 0) {
    const Vector &b = elePtr->getM_Force(v, 1.0);
    res.Assemble(b, elePtr->getID(), 1.0);
  }

  // loop over the DOF_Groups
  DOF_Group *dofPtr;
  DOF_GrpIter &theDofs = theAnalysisModel->getDOFs();
  while ((dofPtr = theDofs()) != 0) {
    const Vector &a = dofPtr->getM_Force(v, 1.0);      
    res.Assemble(a, dofPtr->getID(), 1.0);
  }
  return 0;
}

double IncrementalIntegrator::getCFactor(void)
{
  return 0;
}

