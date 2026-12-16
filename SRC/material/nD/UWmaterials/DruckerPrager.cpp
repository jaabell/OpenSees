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

// $Revision: 1.2 $
// $Date: 2010-02-04 20:50:27 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/DruckerPrager.cpp,v $
                                                                      
// Written: Kathryn Petek, Peter Mackenzie-Helnwein, and Pedro Arduino
// Created: 12/04
// Modified: 06/09
//
// Description: This file contains the implementation for the DruckerPrager class.
// In its original version this file was called DruckerPragerTensionCutoff.
//				
//		This implementation of Drucker-Prager allows for non-associative flow 
//		through the use of the rho_bar parameter.  It also includes linear 
//		kinematic hardening and linear and nonlinear isotropic hardening.
//

#include <DruckerPrager.h>
#include <DruckerPrager3D.h>
#include <DruckerPragerPlaneStrain.h>

#include <Information.h>
#include <MaterialResponse.h>
#include <Parameter.h>

#include <string.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <LadrunoThreads.h>   // Ladruno WP-258: LadrunoOutputGuard
#include <atomic>             // Ladruno WP-258

const double DruckerPrager :: one3   = 1.0 / 3.0 ;
const double DruckerPrager :: two3   = 2.0 / 3.0 ;
const double DruckerPrager :: root23 = sqrt( 2.0 / 3.0 ) ;

#include <elementAPI.h>
#define OPS_Export 

static int numDruckerPragerMaterials = 0;

OPS_Export void *
OPS_DruckerPragerMaterial(void)
{
  if (numDruckerPragerMaterials == 0) {
    numDruckerPragerMaterials++;
    opserr << "DruckerPrager nDmaterial - Written: K.Petek, P.Mackenzie-Helnwein, P.Arduino, U.Washington\n";
  }

  // Pointer to a uniaxial material that will be returned
  NDMaterial *theMaterial = 0;

  int numArgs = OPS_GetNumRemainingInputArgs();

  if (numArgs < 12) {
    opserr << "Want: nDMaterial DruckerPrager tag? K? G? sigma_y? rho? rho_bar? Kinf? Ko? delta1? delta2? H? theta? <massDensity? atm?>" << endln;
    return 0;	
  }
  
  int tag;
  double dData[14];

  int numData = 1;
  if (OPS_GetInt(&numData, &tag) != 0) {
    opserr << "WARNING invalid nDMaterial DruckerPrager material  tag" << endln;
    return 0;
  }
  if (numArgs == 12) {
      numData = 11;
  } else if (numArgs == 13) {
      numData = 12;
  } else {
	  numData = 13;
  }

  if (OPS_GetDouble(&numData, dData) != 0) {
    opserr << "WARNING invalid material data for nDMaterial DruckerPrager material  with tag: " << tag << endln;
    return 0;
  }

  if (numArgs == 12) {
	theMaterial = new DruckerPrager(tag, 0, dData[0], dData[1], dData[2], dData[3], dData[4], dData[5],
				    dData[6], dData[7], dData[8], dData[9], dData[10]);
  } else if (numArgs  == 13) {
    theMaterial = new DruckerPrager(tag, 0, dData[0], dData[1], dData[2], dData[3], dData[4], dData[5],
				    dData[6], dData[7], dData[8], dData[9], dData[10], dData[11]);
  } else {
    theMaterial = new DruckerPrager(tag, 0, dData[0], dData[1], dData[2], dData[3], dData[4], dData[5],
				    dData[6], dData[7], dData[8], dData[9], dData[10], dData[11], dData[12]);
  }

  if (theMaterial == 0) {
    opserr << "WARNING ran out of memory for nDMaterial DruckerPrager material  with tag: " << tag << endln;
  }

  return theMaterial;
}



//full constructor
DruckerPrager::DruckerPrager(int tag, int classTag, double bulk, double shear, double s_y, double r,
			                                        double r_bar, double Kinfinity, double Kinit, double d1,
			                                        double d2, double H, double t, double mDen, double atm)
  : NDMaterial(tag,classTag),
    mEpsilon(6), 
    mEpsilon_n_p(6),
    mEpsilon_n1_p(6),
    mSigma(6),
    mBeta_n(6),
    mBeta_n1(6),
    mCe(6,6),
    mCep(6,6),
    mI1(6),
    mIIvol(6,6),
    mIIdev(6,6),
    mState(5),
    mLadBranchVec(8),  // Ladruno ADR-95
	mLadTangentVec(36) // Ladruno ADR-95 (P4)
{
	massDen  =  mDen;
    mKref    =  bulk;
    mGref    =  shear;
    mPatm	 =  atm;
    mK       =  bulk;
    mG       =  shear;
    msigma_y =  s_y;
    mrho     =  r;
    mrho_bar =  r_bar;
	mKinf    =  Kinfinity;
	mKo      =  Kinit;
	mdelta1  =  d1; 
	mdelta2  =  d2;
    mHard    =  H;
    mtheta   =  t;
	if (mrho == 0.0) { 
		mTo = 1e10;
	}
	else { 
		mTo = root23*msigma_y/mrho; 
	}
	// set the elastic flag
	//  0 = elastic+no param update; 1 = elastic+param update; 2 = elastoplastic+no param update (default)
	mElastFlag = 2;

	// Use these values to deactivate yield surface 1 - Create Pure Tension Cutoff
	//msigma_y = 1e10;
	//mTo      = 100;

    this->initialize();
}
   
//null constructor
// Ladruno WP-301: delegates to the class-tag null constructor below (same members, tag 0)
DruckerPrager ::DruckerPrager  () 
    : DruckerPrager(0)
{
}

// Ladruno WP-301: the null constructor body, with the class tag the subclass passes
DruckerPrager ::DruckerPrager  (int classTag) 
    : NDMaterial(0, classTag),
    mEpsilon(6), 
    mEpsilon_n_p(6),
    mEpsilon_n1_p(6),
    mSigma(6),
    mBeta_n(6),
    mBeta_n1(6),
	mCe(6,6),
	mCep(6,6),
	mI1(6),
    mIIvol(6,6),
    mIIdev(6,6),
	mState(5),
	mLadBranchVec(8),  // Ladruno ADR-95
	mLadTangentVec(36) // Ladruno ADR-95 (P4)
{
	massDen  =  0.0;
    mKref    =  0.0;
    mGref    =  0.0;
    mPatm	 =  101.0;
    mK       =  0.0;
    mG       =  0.0;
    msigma_y =  1e+10;
    mrho     =  0.0;
    mrho_bar =  0.0;
	mKinf    =  0.0;
	mKo      =  0.0;
	mdelta1  =  0.0;
	mdelta2  =  0.0;
    mHard    =  0.0;
    mtheta   =  0.0;
	mTo      =  0.0;

	mElastFlag = 2;

    this->initialize();
}

//destructor
DruckerPrager::~DruckerPrager  ()
{
}

//zero internal variables
void DruckerPrager::initialize( )
{
    mEpsilon.Zero();
    mEpsilon_n_p.Zero();
    mEpsilon_n1_p.Zero();

    mSigma.Zero();
    mBeta_n.Zero();
    mBeta_n1.Zero();

	mAlpha1_n = 0.0;
	mAlpha1_n1 = 0.0;
	mAlpha2_n = 0.0;
	mAlpha2_n1 = 0.0;
    mFlag = 1;

 	mHprime = (1-mtheta)*mHard;

    // 2nd order Identity Tensor
    mI1.Zero();
    mI1(0) = 1;
    mI1(1) = 1;
    mI1(2) = 1;

    // 4th order Volumetric Tensor
    // IIvol = I1 tensor I1
    mIIvol.Zero();
    mIIvol(0,0) = 1;
    mIIvol(0,1) = 1;
    mIIvol(0,2) = 1;
    mIIvol(1,0) = 1;
    mIIvol(1,1) = 1;
    mIIvol(1,2) = 1;
    mIIvol(2,0) = 1;
    mIIvol(2,1) = 1;
    mIIvol(2,2) = 1;

    // 4th order Deviatoric Tensor
    // Note:  this is the contravariant form!
    //        usable for s^a = 2G * IIdev^ab * epsilon_b
    // (Need a different form for s^a = IIdev ^a_b * sigma^a)
    mIIdev.Zero();
    mIIdev(0,0) = two3;
    mIIdev(0,1) = -one3;
    mIIdev(0,2) = -one3;
    mIIdev(1,0) = -one3;
    mIIdev(1,1) = two3;
    mIIdev(1,2) = -one3;
    mIIdev(2,0) = -one3;
    mIIdev(2,1) = -one3;
    mIIdev(2,2) = two3;
    mIIdev(3,3) = 0.5;
    mIIdev(4,4) = 0.5;
    mIIdev(5,5) = 0.5;

    mCe  = mK * mIIvol + 2*mG*mIIdev;
    mCep = mCe;
	mState.Zero();

	// Ladruno ADR-95: diagnostic bookkeeping only (never read by the algebra).
	mLadBranch       = 0;
	mLadGamma0       = 0.0;
	mLadGamma1       = 0.0;
	mLadF1Trial      = 0.0;
	mLadF2Trial      = 0.0;
	mLadForcedAccept = 0;
	mLadI1           = 0.0;
	mLadBranchVec.Zero();
	mLadTangentVec.Zero();
}


NDMaterial * DruckerPrager::getCopy (const char *type)
{
  	if (strcmp(type,"PlaneStrain2D") == 0 || strcmp(type,"PlaneStrain") == 0) {
		DruckerPragerPlaneStrain *clone;
		clone = new DruckerPragerPlaneStrain(this->getTag(), mK, mG, msigma_y, mrho, mrho_bar, mKinf, mKo,
		                                                     mdelta1, mdelta2, mHard, mtheta, massDen, mPatm);
		return clone;
	} else if (strcmp(type,"ThreeDimensional")==0 || strcmp(type, "3D") ==0) {  
		DruckerPrager3D *clone;
     	clone = new DruckerPrager3D(this->getTag(),  mK, mG, msigma_y, mrho, mrho_bar, mKinf, mKo,
		                                             mdelta1, mdelta2, mHard, mtheta, massDen, mPatm);
	 	return clone;
  	} else {
	  	opserr << "DruckerPrager::getCopy failed to get copy: " << type << endln;
	  	return 0;
  	}
}

int DruckerPrager::commitState (void)
{
    mEpsilon_n_p = mEpsilon_n1_p;
    mAlpha1_n    = mAlpha1_n1; 
	mAlpha2_n    = mAlpha2_n1; 
    mBeta_n      = mBeta_n1;

    return 0;
}
 
int DruckerPrager::revertToLastCommit (void)
{
    return 0;
}

int DruckerPrager::revertToStart(void)
{
	if (ops_InitialStateAnalysis) {
		// do nothing, keep state variables from last step
	} else {
		// normal call for revertToStart (not initialStateAnalysis)
    	this->initialize();
	}

    return 0;
}

NDMaterial*
DruckerPrager::getCopy (void)
{
  opserr << "DruckerPrager::getCopy -- subclass responsibility\n"; 
  exit(-1);
  return 0;
}

const char*
DruckerPrager::getType (void) const
{
    opserr << "DruckerPrager::getType -- subclass responsibility\n";
    exit(-1);
    return 0;
}

int
DruckerPrager::getOrder (void) const
{
    opserr << "DruckerPrager::getOrder -- subclass responsibility\n";
    exit(-1);
    return 0;
}

//--------------------Plasticity-------------------------------------
//plasticity integration routine
void DruckerPrager:: plastic_integrator( ) 
{
		bool okay;		// boolean variable to ensure satisfaction of multisurface kuhn tucker conditions
		double f1;
		double f2;
		double norm_eta;
		double Invariant_1;
		double Invariant_ep;
		double norm_ep;
		double norm_dev_ep;
		Vector epsilon_e(6);
		Vector s(6);
		Vector eta(6);
		Vector dev_ep(6);
		Vector Jact(2);

		double fTOL;
		double gTOL;
		fTOL = 0.0;
		gTOL = -1.0e-10;
		
        double NormCep;

		double alpha1;			// hardening parameter for DP surface
		double alpha2;			// hardening parameter for tension cut-off
		Vector n(6);			// normal to the yield surface in strain space
		Vector R(2);			// residual vector
		Vector gamma(2);		// vector of consistency parameters
		Vector dgamma(2);		// incremental vector of consistency parameters
		Matrix g(2,2);			// jacobian of the corner region (return map)
		Matrix g_contra(2,2);	// inverse of jacobian of the corner region

        // set trial state:

        // epsilon_n1_p_trial = ..._n1_p  = ..._n_p
        mEpsilon_n1_p = mEpsilon_n_p;

		// alpha1_n+1_trial
		mAlpha1_n1 = mAlpha1_n;
		// alpha2_n+1_trial
		mAlpha2_n1 = mAlpha2_n;

        // beta_n+1_trial
        mBeta_n1 = mBeta_n;

        // epsilon_elastic = epsilon_n+1 - epsilon_n_p
		epsilon_e = mEpsilon - mEpsilon_n1_p;

        // trial stress
		mSigma = mCe*epsilon_e;

        // deviator stress tensor: s = 2G * IIdev * epsilon_e
        //I1_trial
		Invariant_1 = ( mSigma(0) + mSigma(1) + mSigma(2) );

        // s_n+1_trial
		s = mSigma - (Invariant_1/3.0)*mI1;

        //eta_trial = s_n+1_trial - beta_n;
		eta = s - mBeta_n;
		
		// compute yield function value (contravariant norm)
        norm_eta = sqrt(eta(0)*eta(0) + eta(1)*eta(1) + eta(2)*eta(2) + 2*(eta(3)*eta(3) + eta(4)*eta(4) + eta(5)*eta(5)));

		// Ladruno ADR-95 (P4): latch the TRIAL deviatoric norm.  `norm_eta` is
		// overwritten near the end of this routine with the RETURNED norm (it
		// feeds mState(1)), but the consistent tangent needs the TRIAL one --
		// see the derivation block above the Cep assembly.
		double norm_eta_trial = norm_eta;

        // f1_n+1_trial
		f1 = norm_eta + mrho*Invariant_1 - root23*Kiso(mAlpha1_n1);

		// f2_n+1_trial
		f2 = Invariant_1 - T(mAlpha2_n1);

		// Ladruno ADR-95 (P0 instrumentation): latch the TRIAL yield-function
		// values now, because the return map below overwrites f1/f2 with their
		// post-correction values.  Write-only diagnostics; no behaviour change.
		mLadF1Trial      = f1;
		mLadF2Trial      = f2;
		mLadForcedAccept = 0;
		
		// update elastic bulk and shear moduli 
 		this->updateElasticParam();

		// check trial state
		int count = 1;
		if ((f1<=fTOL) && (f2<=fTOL) || mElastFlag < 2) {

			okay = true;
			// trial state = elastic state - don't need to do any updates.
			mCep = mCe;
			count = 0;

			// set state variables for recorders
            Invariant_ep = 	mEpsilon_n1_p(0)+mEpsilon_n1_p(1)+mEpsilon_n1_p(2);

			norm_ep  = sqrt(mEpsilon_n1_p(0)*mEpsilon_n1_p(0) + mEpsilon_n1_p(1)*mEpsilon_n1_p(1) + mEpsilon_n1_p(2)*mEpsilon_n1_p(2)
                           + 0.5*(mEpsilon_n1_p(3)*mEpsilon_n1_p(3) + mEpsilon_n1_p(4)*mEpsilon_n1_p(4) + mEpsilon_n1_p(5)*mEpsilon_n1_p(5)));
			
			dev_ep = mEpsilon_n1_p - one3*Invariant_ep*mI1;

            norm_dev_ep  = sqrt(dev_ep(0)*dev_ep(0) + dev_ep(1)*dev_ep(1) + dev_ep(2)*dev_ep(2)
                           + 0.5*(dev_ep(3)*dev_ep(3) + dev_ep(4)*dev_ep(4) + dev_ep(5)*dev_ep(5)));

			mState(0) = Invariant_1;
			mState(1) = norm_eta;
       		mState(2) = Invariant_ep;
        	mState(3) = norm_dev_ep;
			mState(4) = norm_ep;

			// Ladruno ADR-95: elastic branch.  Set here too, so the reported state
			// can never go stale from an earlier plastic step.
			mLadBranch = 0;
			mLadGamma0 = 0.0;
			mLadGamma1 = 0.0;
			mLadI1     = Invariant_1;
			return;
		}
		else {
			// plastic correction required
			okay = false;

			// determine number of active surfaces.  size & fill Jact
			if ( (f1 > fTOL ) && (f2 <= fTOL) ) {
				// f1 surface only
				Jact(0) = 1;
				Jact(1) = 0;
			}
			else if ( (f1 <= fTOL ) && (f2 > fTOL) ) {
				// f2 surface only
				Jact(0) = 0;
				Jact(1) = 1;
			}
			else if ( (f1 > fTOL ) && (f2 > fTOL) ) {
				// both surfaces active
				Jact(0) = 1;
				Jact(1) = 1;
			}
		} 

		//-----------------MultiSurface Placity Return Map--------------------------------------
		while (!okay) {

			alpha1 = mAlpha1_n;
			alpha2 = mAlpha2_n;
	
			//  n = eta / norm_eta;  (contravaraint)
			if (norm_eta < 1.0e-13) {
				n.Zero();
			} else {
				n = eta/norm_eta;
			}
			
			// initialize R, gamma1, gamma2, dgamma1, dgamma2 = 0
			R.Zero();  
			gamma.Zero(); 
			dgamma.Zero();
			// initialize g such that det(g) = 1
			g(0,0) = 1; 
			g(1,1) = 1;
			g(1,0) = 0;
			g(0,1) = 0;

			// Newton procedure to compute nonlinear gamma1 and gamma2
			//initialize terms
			// Ladruno ADR-95 (P4): INDEX-driven assembly.  `Jact` carries FLAGS
			// (0/1), one per surface -- see the fill above and the re-activation
			// logic below -- so the upstream loop, which switched on the VALUE
			// (`Jact(i) == 1` / `== 2`), had a dead second arm: `Jact(i)` is
			// never 2.  At the corner both i = 0 and i = 1 took the `== 1` arm
			// and wrote ROW 0 twice, leaving R(1) = 0 and g(1,1) at the dummy 1
			// from the det(g) = 1 initialisation -- hence gamma(1) == 0
			// identically and I1 never returned to the tension cutoff -- and on
			// the f2-only set it assembled the f1 residual into row 0, i.e. a
			// cone return for a pure cutoff step.  The row index is the SURFACE
			// index, not the loop counter.
			if (Jact(0) == 1) {
				R(0) = norm_eta - (2*mG + two3*mHprime)*gamma(0) + mrho*Invariant_1
					   - 9*mK*mrho*mrho_bar*gamma(0) - 9*mK*mrho*gamma(1) - root23*Kiso(alpha1);
				g(0,0) = -2*mG - two3*(mHprime + Kisoprime(alpha1)) - 9*mK*mrho*mrho_bar;
			}
			if (Jact(1) == 1) {
				R(1) = Invariant_1 - 9*mK*mrho_bar*gamma(0) - 9*mK*gamma(1) - T(alpha2);
				g(1,1) = -9*mK + mdelta2*T(alpha2);
			}
			if (Jact(0) == 1 && Jact(1) == 1) {
				g(0,1) = -9*mK*mrho;
				g(1,0) = mrho_bar*(-9*mK + mdelta2*T(alpha2));
			} 
			g.Invert(g_contra);

			// iteration counter
			int m = 0;

			//iterate
			while ((fabs(R.Norm()) > 1e-10) && (m < 10)) {

				dgamma = -1*g_contra * R;
				gamma += dgamma;

				//update alpha1 and alpha2
				alpha1 = mAlpha1_n + root23*gamma(0);
				alpha2 = mAlpha2_n + mrho_bar*gamma(0) + gamma(1);

				// reset g & R matrices
				g(0,0) = 1;
				g(1,1) = 1;
				g(1,0) = 0;
				g(0,1) = 0;
				R.Zero();
				// Ladruno ADR-95 (P4): index-driven -- see the block above.
				if (Jact(0) == 1) {
					R(0) = norm_eta - (2*mG + two3*mHprime)*gamma(0) + mrho*Invariant_1
						   - 9*mK*mrho*mrho_bar*gamma(0) - 9*mK*mrho*gamma(1) - root23*Kiso(alpha1);
					g(0,0) = -2*mG - two3*(mHprime + Kisoprime(alpha1)) - 9*mK*mrho*mrho_bar;
				}
				if (Jact(1) == 1) {
					R(1) = Invariant_1 - 9*mK*mrho_bar*gamma(0) - 9*mK*gamma(1) - T(alpha2);
					g(1,1) = -9*mK + mdelta2*T(alpha2);
				}
				if (Jact(0) == 1 && Jact(1) == 1) {
					g(0,1) = -9*mK*mrho;
					g(1,0) = mrho_bar*(-9*mK + mdelta2*T(alpha2));
				} 
				g.Invert(g_contra);

				m++;
			}

			// check maintain Kuhn-Tucker conditions
			f1 = norm_eta - (2*mG + two3*mHprime)*gamma(0) + mrho*Invariant_1 
							-9*mK*mrho*mrho_bar*gamma(0) - 9*mK*mrho*gamma(1) - root23*Kiso(alpha1);
			f2 = Invariant_1 - 9*mK*mrho_bar*gamma(0) - 9*mK*gamma(1) - T(alpha2);

			if ( count > 100 ) {
				okay = true;
                break;
			}

			// check active surfaces
			if ((Jact(0) == 1) && (Jact(1) == 0)) {
				// f2 may be > or < f2_tr because of softening of f2 related to alpha1
				if (f2 >= fTOL) {
					// okay = false;
					Jact(0) = 1;
					Jact(1) = 1;
					count += 1;

				} else {
					okay = true;

				}
			} else if ((Jact(0) == 0) && (Jact(1) == 1)) {
				// f1 will always be less than f1_tr
				okay = true;
			} else if ((Jact(0) == 1) && (Jact(1) == 1)) {
				if ((gamma(0) <= gTOL) && (gamma(1) > gTOL)){
					// okay = false;
					Jact(0) = 0;
					Jact(1) = 1;
					count += 1;
				} else if ((gamma(0) > gTOL) && (gamma(1) <= gTOL)){
					// okay = false;
					Jact(0) = 1;
					Jact(1) = 0;
					count += 1;
				} else if ((gamma(0) > gTOL) && (gamma(1) > gTOL)) {
					okay = true;
				}
			}
							
			if ( (count > 3) && (!okay) ) {
				Jact(0) = 1;
				Jact(1) = 1;
				count += 100;
				mLadForcedAccept = 1;   // Ladruno ADR-95: the bailout fired
			}

			if ( count > 3 ) {
				LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr is shared under threads
				opserr << "Jact = " << Jact;
				opserr << "count = " << count << endln;
			}

		} // end of while(!okay) loop


		//update everything and exit!

		Vector b1(6);
		Vector b2(6);
		Vector n_covar(6);
		Vector temp1(6);
		Vector temp2(6);

		// update alpha1 and alpha2
		mAlpha1_n1 = alpha1;
		mAlpha2_n1 = alpha2;

		//update epsilon_n1_p
		//first calculate n_covar
		// n_a = G_ab * n^b = covariant
		n_covar(0) = n(0);
		n_covar(1) = n(1);
		n_covar(2) = n(2);
		n_covar(3) = 2*n(3);
		n_covar(4) = 2*n(4);
		n_covar(5) = 2*n(5);
		mEpsilon_n1_p = mEpsilon_n_p + (mrho_bar*gamma(0) + gamma(1))*mI1 + gamma(0)*n_covar;

           
        Invariant_ep = 	mEpsilon_n1_p(0)+mEpsilon_n1_p(1)+mEpsilon_n1_p(2);

		norm_ep  = sqrt(mEpsilon_n1_p(0)*mEpsilon_n1_p(0) + mEpsilon_n1_p(1)*mEpsilon_n1_p(1) + mEpsilon_n1_p(2)*mEpsilon_n1_p(2)
                           + 0.5*(mEpsilon_n1_p(3)*mEpsilon_n1_p(3) + mEpsilon_n1_p(4)*mEpsilon_n1_p(4) + mEpsilon_n1_p(5)*mEpsilon_n1_p(5)));
			
		dev_ep = mEpsilon_n1_p - one3*Invariant_ep*mI1;

        norm_dev_ep  = sqrt(dev_ep(0)*dev_ep(0) + dev_ep(1)*dev_ep(1) + dev_ep(2)*dev_ep(2)
                     + 0.5*(dev_ep(3)*dev_ep(3) + dev_ep(4)*dev_ep(4) + dev_ep(5)*dev_ep(5)));

		// update sigma
		mSigma -= (3*mK*mrho_bar*gamma(0) + 3*mK*gamma(1))*mI1 + 2*mG*gamma(0)*n;

		s            -= 2*mG*gamma(0) * n;
		Invariant_1  -= 9*mK*mrho_bar*gamma(0) + 9*mK*gamma(1);
		//mSigma        = s + Invariant_1/3.0 * mI1;

		//update beta_n1
		mBeta_n1 = mBeta_n - (two3*mHprime*gamma(0))*n;

		//eta_n+1 = s_n+1 - beta_n+1;
		eta = s - mBeta_n1;
        norm_eta = sqrt(eta(0)*eta(0) + eta(1)*eta(1) + eta(2)*eta(2) + 2*(eta(3)*eta(3) + eta(4)*eta(4) + eta(5)*eta(5)));
			
		// update Cep
		// note: Cep is contravariant
		//
		// -----------------------------------------------------------------
		// Ladruno ADR-95 (P4) -- CONSISTENT TANGENT, derivation.
		//
		// Return map (n = eta_trial/||eta_trial|| is FROZEN at the trial state;
		// eta is never updated inside the Newton loop):
		//
		//   sig     = sig_tr - 3K*(rb*g0 + g1)*1 - 2G*g0*n
		//   I1      = I1_tr  - 9K*(rb*g0 + g1)
		//   ||eta|| = ||eta_tr|| - (2G + (2/3)H')*g0
		//   a1      = a1_n + sqrt(2/3)*g0 ,   a2 = a2_n + rb*g0 + g1
		//
		// with rb = rho_bar, g0 = gamma(0), g1 = gamma(1), T(a2) = To*exp(-d2*a2)
		// so T'(a2) = -d2*T(a2).  Residuals R0 = f1, R1 = f2 are assembled ONLY
		// for active surfaces; an inactive row keeps R = 0 and g = 1, so its
		// dgamma is identically 0 and the 2x2 solve degenerates cleanly to 1x1.
		//
		//   g00 = dR0/dg0 = -2G - (2/3)(H' + K'(a1)) - 9K*rho*rb
		//   g01 = dR0/dg1 = -9K*rho
		//   g10 = dR1/dg0 = -9K*rb - rb*T'(a2) = rb*(-9K + d2*T(a2))
		//   g11 = dR1/dg1 = -9K    -    T'(a2) =     -9K + d2*T(a2)
		//
		// Strain sensitivity of the residuals at frozen gamma (trial state only):
		//   dR0/deps = d||eta_tr||/deps + rho*dI1_tr/deps = 2G*n + 3K*rho*1 = b1
		//   dR1/deps =                         dI1_tr/deps =        3K*1     = b2
		//   =>  dgamma = -g^{-1} b : deps , i.e.
		//       temp1 = g^-1(0,0)*b1 + g^-1(0,1)*b2       ( dg0        = -temp1:deps )
		//       temp2 = rb*temp1 + g^-1(1,0)*b1 + g^-1(1,1)*b2
		//                                                 ( rb*dg0+dg1 = -temp2:deps )
		//
		// and, since dn/deps = (2G/||eta_TRIAL||)*(IIdev - n(x)n),
		//
		//   Cep = Ce + 3K*1(x)temp2 + 2G*n(x)temp1
		//            - (4G^2*g0/||eta_TRIAL||)*(IIdev - n(x)n)
		//
		// The first three terms are exactly as upstream wrote them and are
		// CORRECT.  (The ADR-95 review reported a spurious 27K^2*rho/2G term and
		// a wrong temp2 factor here; those were SYMPTOMS of the wrong Jacobian
		// -- g(1,1) stuck at the dummy 1 -- not of these lines.  With g
		// assembled index-driven they evaluate to the review's own target
		// values; see the sanity check below.)
		//
		// The one wrong factor in this block is the DENOMINATOR of the last
		// term: upstream divides by the norm of the RETURNED eta (recomputed
		// just above, for mState(1)), where the radial return requires the
		// TRIAL norm.  Consequences of the upstream form:
		//   * on the cone it OVER-SOFTENS: the deviatoric factor
		//     1 - 2G*g0/||eta_final|| goes NEGATIVE as soon as
		//     2G*g0 > ||eta_tr||/2 (H' = 0), i.e. the tangent acquires a
		//     negative-definite deviatoric part on ordinary plastic steps;
		//   * at the corner of a non-hardening DP the return lands exactly on
		//     the apex (||eta_final|| = 0) and it is a divide by zero.
		//
		// Sanity check -- corner, rb = H = theta = d2 = 0:
		//   g = [[-2G, -9K*rho],[0, -9K]] , det g = 18GK
		//   g^-1 = [[-1/2G, rho/2G],[0, -1/9K]] , temp1 = -n , temp2 = -(1/3)*1
		//   =>  Cep = 2G*(1 - 2G*g0/||eta_tr||)*(IIdev - n(x)n)
		// the volumetric part cancels EXACTLY (both surfaces pin I1), and at the
		// apex 2G*g0 = ||eta_tr|| so Cep = 0 -- mathematically correct (the
		// returned stress is pinned at sig = (T/3)*1) and caught by the NormCep
		// floor below.
		// -----------------------------------------------------------------
		if ((Jact(0) == 1) && (Jact(1) == 0)) {
			b1 = 2*mG*n + 3*mK*mrho*mI1;
			b2.Zero();
		} else if ((Jact(0) == 0) && (Jact(1) == 1)){
			b1.Zero();
			b2 = 3*mK*mI1;
		} else if ((Jact(0) == 1) && (Jact(1) == 1)){
			b1 = 2*mG*n + 3*mK*mrho*mI1;
			b2 = 3*mK*mI1;
		}

		temp1 = g_contra(0,0)*b1 + g_contra(0,1)*b2;  
		temp2 = mrho_bar*temp1 + g_contra(1,0)*b1 + g_contra(1,1)*b2;

		// Ladruno ADR-95 (P4): TRIAL norm (see the derivation above), guarded --
		// a purely volumetric trial has ||eta_tr|| = 0 together with gamma(0) = 0,
		// and upstream's `4*G*G/norm*gamma(0)` evaluates inf*0 = NaN there.
		// The guard matches the one already used for n at the top of the loop.
		double devSoft = 0.0;
		if (norm_eta_trial > 1.0e-13)
			devSoft = 4*mG*mG/norm_eta_trial*gamma(0);

		NormCep = 0.0;
		for (int i = 0; i < 6; i++){
			for (int j = 0; j < 6; j++) {
				mCep(i,j) = mCe(i,j)
						  + 3*mK * mI1(i)*temp2(j)
						  + 2*mG * n(i)*temp1(j)
						  - devSoft * (mIIdev(i,j) - n(i)*n(j));
				NormCep += mCep(i,j)*mCep(i,j);
			}
		}

		if ( NormCep < 1e-10){
			mCep = 1.0e-3 * mCe;
			// Ladruno ADR-95 (P4): throttle this message.  With the corner
			// return map fixed, a non-hardening DP apex has an exactly ZERO
			// consistent tangent (see the derivation above), so this floor is
			// now reached legitimately at every apex GP; unthrottled it floods
			// the log of a field run with millions of identical lines.
			// Ladruno WP-258: an atomic claim (one process-wide budget of 10, as
			// before) and the output guard, so threaded instances neither race on
			// the count nor interleave in opserr. Serial output is unchanged.
			static std::atomic<int> ladNormCepMsgCount(0);
			if (ladNormCepMsgCount.load(std::memory_order_relaxed) < 10) {
				const int ladMsg = ladNormCepMsgCount.fetch_add(1, std::memory_order_relaxed);
				if (ladMsg < 10) {
					LadrunoOutputGuard ladrunoOut;
					opserr << "NormCep = " << NormCep << endln;
					if (ladMsg == 9)
						opserr << "DruckerPrager: further NormCep messages suppressed (Ladruno ADR-95)\n";
				}
			}
		}

		mState(0) = Invariant_1;
		mState(1) = norm_eta;
        mState(2) = Invariant_ep;
        mState(3) = norm_dev_ep;
		mState(4) = norm_ep;

		// Ladruno ADR-95: record the FINAL active set (after the whole
		// while(!okay) multisurface loop), not the initial guess:
		//   1 = f1 only (cone), 2 = f2 only (tension cutoff), 3 = corner.
		mLadBranch = (int)Jact(0) + 2*(int)Jact(1);
		mLadGamma0 = gamma(0);
		mLadGamma1 = gamma(1);
		mLadI1     = Invariant_1;   // I1 of the RETURNED stress (== mState(0))

	return;
}

int DruckerPrager::updateElasticParam( )
{
    double Sigma_mean = 0.0;
	if ( mElastFlag == 1 && mFlag == 1){
		Sigma_mean = -one3*(mSigma(0)+mSigma(1)+mSigma(2));
        if (Sigma_mean < 0.0) Sigma_mean = 0.0;  // prevents modulus update for cases where tension exists 
        mK = mKref * pow(1+(Sigma_mean/mPatm), 0.5);
        mG = mGref * pow(1+(Sigma_mean/mPatm), 0.5);
   		mCe  = mK * mIIvol + 2*mG*mIIdev;
        mFlag = 0;
		//opserr << "Plastic Integrator -->" << "K = " << mK  << "  G =" << mG << endln;
	} else if ( mElastFlag != 1 ){
        mFlag = 1;
	}

	return 0;
}

double DruckerPrager::Kiso(double alpha1)
{
	return msigma_y + mtheta * mHard * alpha1 + (mKinf - mKo) * (1 - exp(-mdelta1 * alpha1));
}


double DruckerPrager::Kisoprime(double alpha1)
{
	return mtheta * mHard + (mKinf - mKo) * mdelta1*  exp(-mdelta1 * alpha1);
}

double DruckerPrager:: T(double alpha2) 
{
	return mTo * exp(-mdelta2 * alpha2);
}


double DruckerPrager::deltaH(double dGamma)
{
	return mHprime * root23 * dGamma;
}


Vector DruckerPrager::getState()
{
	return mState;
}


// ---------------------------------------------------------------------------
// Ladruno ADR-95 (P0 instrumentation) -- read-only diagnostics.
//
// ladrunoDetAmin(): minimum over ~200 deterministic unit directions n of
//   det(A) / (2G)^3,   A_ik = n_j C_ijkl n_l   (the ACOUSTIC TENSOR),
// built from the material's CURRENT consistent tangent mCep (the operator left
// by the last plastic_integrator() call -- mCe on the elastic path).  A zero
// crossing is the Rudnicki-Rice loss-of-ellipticity condition (ADR-95 H2).
//
// VOIGT -> 4th-ORDER MAPPING.  This class stores tangents in the OpenSees 3D
// convention, ordering (11, 22, 33, 12, 23, 31), acting on ENGINEERING shear
// strain: see initialize(), where mIIdev(3,3) = mIIdev(4,4) = mIIdev(5,5) = 0.5
// so that sigma_12 = 2G * 0.5 * gamma_12 = G * gamma_12.  With
//
//     vidx[i][j] = { {0,3,5}, {3,1,4}, {5,4,2} }
//
// the mapping is a PLAIN index substitution, with NO 1/2 anywhere:
//
//     C_ijkl = mCep( vidx[i][j], vidx[k][l] )
//
// Rows: mCep row a = vidx[i][j] already IS sigma_ij, so no factor.
// Columns: the stored coefficient multiplies gamma_kl = 2*eps_kl, and the
// tensorial contraction C_ijkl eps_kl runs over BOTH (k,l) and (l,k) --
// the two cancel exactly, so C_ij12 = mCep(a,3), not half of it.  (Sanity
// check, and the reason the unit test pins a closed form: for isotropic
// elasticity this gives A = (lambda+mu) n(x)n + mu I, hence
// det(A) = (K + 4G/3) * G^2 for ANY unit n.  Putting a 1/2 on the shear
// columns instead returns 0.1224 where the closed form is 0.4792 -- the
// error this comment exists to prevent.)
//
// Normalising by (2G)^3 keeps det(A) O(1) in the elastic range.
double DruckerPrager::ladrunoDetAmin(void)
{
	static const int vidx[3][3] = { {0, 3, 5}, {3, 1, 4}, {5, 4, 2} };

	const int    NDIR = 200;
	const double GA   = 3.14159265358979323846 * (3.0 - sqrt(5.0));  // golden angle
	double scale = 2.0 * mG;
	if (!(scale > 0.0))
		scale = 1.0;
	const double norm3 = scale * scale * scale;

	double detMin = 0.0;
	bool   first  = true;

	for (int p = 0; p < NDIR; p++) {
		// Fibonacci sphere -- deterministic, no RNG, reproducible across runs.
		double nz  = 1.0 - (2.0 * p + 1.0) / (double)NDIR;
		double rxy = 1.0 - nz * nz;
		rxy = (rxy > 0.0) ? sqrt(rxy) : 0.0;
		double phi = GA * (double)p;
		double nv[3] = { rxy * cos(phi), rxy * sin(phi), nz };

		double A[3][3];
		for (int i = 0; i < 3; i++) {
			for (int k = 0; k < 3; k++) {
				double a = 0.0;
				for (int j = 0; j < 3; j++) {
					for (int l = 0; l < 3; l++)
						a += nv[j] * nv[l] * mCep(vidx[i][j], vidx[k][l]);
				}
				A[i][k] = a;
			}
		}

		double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
		           - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
		           + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
		det /= norm3;

		if (first || det < detMin) {
			detMin = det;
			first  = false;
		}
	}

	return detMin;
}

// Ladruno ADR-95: the `ladrunoBranch` response payload.
//   [0] branch of the LAST plastic_integrator() call:
//       0 elastic, 1 f1 only (cone), 2 f2 only (tension cutoff), 3 corner
//       -- the FINAL Jact after the while(!okay) loop, not the initial guess
//   [1] gamma(0)          plastic multiplier of f1 (0 when elastic)
//   [2] gamma(1)          plastic multiplier of f2 (0 when elastic)
//   [3] f1 at the TRIAL state
//   [4] f2 at the TRIAL state
//   [5] forcedAccept      1 if the `count > 3` bailout fired in that call
//   [6] I1                first invariant of the RETURNED stress (== state[0])
//   [7] detAmin           min_n det(n.D_ep.n) / (2G)^3  -- computed HERE only
const Vector &DruckerPrager::getLadrunoBranch(void)
{
	mLadBranchVec(0) = (double)mLadBranch;
	mLadBranchVec(1) = mLadGamma0;
	mLadBranchVec(2) = mLadGamma1;
	mLadBranchVec(3) = mLadF1Trial;
	mLadBranchVec(4) = mLadF2Trial;
	mLadBranchVec(5) = (double)mLadForcedAccept;
	mLadBranchVec(6) = mLadI1;
	mLadBranchVec(7) = this->ladrunoDetAmin();
	return mLadBranchVec;
}

// Ladruno ADR-95 (P4 verification): the CURRENT consistent tangent mCep, all 36
// entries row-major in the OpenSees 3D Voigt order (11,22,33,12,23,31) acting on
// ENGINEERING shear.  Pure observer.  It exists so a test can compare the
// analytic tangent against a finite difference of the return map at the same
// trial state -- the property that failed at the corner before ADR-95 P4.
const Vector &DruckerPrager::getLadrunoTangent(void)
{
	for (int i = 0; i < 6; i++)
		for (int j = 0; j < 6; j++)
			mLadTangentVec(6*i + j) = mCep(i,j);
	return mLadTangentVec;
}


Response*
DruckerPrager::setResponse (const char **argv, int argc, OPS_Stream &output)
{
	Response *theResponse =0;
	const char *matType = this->getType();

	output.tag("NdMaterialOutput");
	output.attr("matType",this->getClassType());
	output.attr("matTag",this->getTag());

	if (strcmp(argv[0],"stress") == 0 || strcmp(argv[0],"stresses") == 0)
		return new MaterialResponse(this, 1, this->getStress());
	else if (strcmp(argv[0],"strain") == 0 || strcmp(argv[0],"strains") == 0)
		return new MaterialResponse(this, 2, this->getStrain());
	else if (strcmp(argv[0], "state") == 0)
		return new MaterialResponse(this, 3, this->getState());
	// Ladruno ADR-95: branch / loss-of-ellipticity diagnostics (read-only).
	else if (strcmp(argv[0], "ladrunoBranch") == 0)
		return new MaterialResponse(this, 95, Vector(8));
	// Ladruno ADR-95 (P4): consistent tangent readout, 36 entries (read-only).
	else if (strcmp(argv[0], "ladrunoTangent") == 0)
		return new MaterialResponse(this, 96, Vector(36));
	else
		return 0;
}

int DruckerPrager::getResponse (int responseID, Information &matInfo)
{
	switch (responseID) {
		case -1:
			return -1;
		case 1:
			if (matInfo.theVector != 0)
				*(matInfo.theVector) = getStress();
			return 0;
		case 2:
			if (matInfo.theVector != 0)
				*(matInfo.theVector) = getStrain();
			return 0;
		case 3:
			if (matInfo.theVector != 0)
				*(matInfo.theVector) = getState();
			return 0;
		case 95:   // Ladruno ADR-95: ladrunoBranch
			if (matInfo.theVector != 0)
				*(matInfo.theVector) = this->getLadrunoBranch();
			return 0;
		case 96:   // Ladruno ADR-95 (P4): ladrunoTangent
			if (matInfo.theVector != 0)
				*(matInfo.theVector) = this->getLadrunoTangent();
			return 0;
		default:
			return -1;
	}
}

int DruckerPrager::setParameter(const char **argv, int argc, Parameter &param)
{
	if (strcmp(argv[0],"materialState") == 0) {
        // switch elastic/plastic state
		return param.addObject(5,this);
	} else if (strcmp(argv[0],"frictionalStrength") == 0) {
        // update rho parameter
		return param.addObject(7,this);
	} else if (strcmp(argv[0],"nonassociativeTerm") == 0) {
        // update nonassociative rho_bar parameter
		return param.addObject(8,this);
	} else if (strcmp(argv[0],"cohesiveIntercept") == 0) {
        // update zero confinement yield strength
		return param.addObject(9,this);
	} else if (strcmp(argv[0],"shearModulus") == 0) {
        // update shear modulus
		return param.addObject(10,this);
	} else if (strcmp(argv[0],"bulkModulus") == 0) {
        // update bulk modulus
		return param.addObject(11,this);
    } else if (strcmp(argv[0],"updateMaterialStage") == 0) {
        return -1;
	} else {
        // invalid parameter type
        opserr << "WARNING: invalid parameter command for DruckerPrager nDMaterial with tag: " << this->getTag() << endln;
        return -1;
    }
    
    return -1;
}

int
DruckerPrager::updateParameter(int responseID, Information &info)
{
	if (responseID == 5) {
        // materialState called - update mElasticFlag
		mElastFlag = (int)info.theDouble;
	} else if (responseID == 7) {
        // frictionalStrength called - update rho and tension cutoff
		mrho = info.theDouble;
		if (mrho == 0.0) { 
			mTo = 1e10;
		} else { 
		    mTo = root23*msigma_y/mrho; 
	    }
	} else if (responseID == 8) {
        // nonassociativeTerm called - update rho_bar
		mrho_bar = info.theDouble;
	} else if (responseID == 9) {
        // cohesiveIntercept called - update sigma_y and tension cutoff
		msigma_y = info.theDouble;
		if (mrho == 0.0) { 
			mTo = 1e10;
		} else { 
		    mTo = root23*msigma_y/mrho; 
	    }
	} else if (responseID == 10) {
        // shearModulus called - update G and Ce
    	mG = info.theDouble;
		mCe  = mK*mIIvol + 2*mG*mIIdev;
	} else if (responseID == 11) {
        // bulkModulus called - update K and Ce
    	mK = info.theDouble;
		mCe  = mK*mIIvol + 2*mG*mIIdev;
  	}

	return 0;
}

int DruckerPrager::sendSelf(int commitTag, Channel &theChannel)
{
	int res = 0;

    // place data in a vector
	static Vector data(45);
	data(0) = this->getTag();
    data(1)  = mKref;
    data(2)  = mGref;
    data(3)  = mK;
    data(4)  = mG;
    data(5)  = msigma_y;
    data(6)  = mrho;
    data(7)  = mrho_bar;
    data(8)  = mKinf;
    data(9)  = mKo;
    data(10) = mdelta1;
    data(11) = mdelta2;
    data(12) = mHard;
    data(13) = mtheta;
    data(14) = massDen;
	data(15) = mPatm;
	data(16) = mTo;
	data(17) = mHprime;	
    data(18) = mAlpha1_n;
    data(19) = mAlpha2_n;
	data(20) = mElastFlag;
	data(21) = mFlag;

	data(22) = mEpsilon(0);
	data(23) = mEpsilon(1);
	data(24) = mEpsilon(2);
	data(25) = mEpsilon(3);
	data(26) = mEpsilon(4);
	data(27) = mEpsilon(5);

	data(28) = mEpsilon_n_p(0);
	data(29) = mEpsilon_n_p(1);
	data(30) = mEpsilon_n_p(2);
	data(31) = mEpsilon_n_p(3);
	data(32) = mEpsilon_n_p(4);
	data(33) = mEpsilon_n_p(5);

	data(34) = mBeta_n(0);
	data(35) = mBeta_n(1);
	data(36) = mBeta_n(2);
	data(37) = mBeta_n(3);
	data(38) = mBeta_n(4);
	data(39) = mBeta_n(5);

	data(40) = mState(0);
	data(41) = mState(1);
	data(42) = mState(2);
	data(43) = mState(3);
	data(44) = mState(4);
	
	res = theChannel.sendVector(this->getDbTag(), commitTag, data);
	if (res < 0) {
		opserr << "WARNING: DruckerPrager::sendSelf - failed to send vector to channel" << endln;
		return -1;
    }
    
    return 0;
}

int DruckerPrager::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)    
{
	int res = 0;

	// receive data
	static Vector data(45);
	res = theChannel.recvVector(this->getDbTag(), commitTag, data);
	if (res < 0) {
		opserr << "WARNING: DruckerPrager::recvSelf - failed to receive vector from channel" << endln;
		return -1;
	}

    // set member variables
	this->setTag((int)data(0));
	mKref      = data(1);
    mGref      = data(2);
    mK         = data(3);
    mG         = data(4);
    msigma_y   = data(5);
    mrho       = data(6);
    mrho_bar   = data(7);
    mKinf      = data(8);
    mKo        = data(9);
    mdelta1    = data(10);
    mdelta2    = data(11);
    mHard      = data(12);
    mtheta     = data(13);
    massDen    = data(14);
	mPatm      = data(15);
	mTo        = data(16);
	mHprime    = data(17);
    mAlpha1_n  = data(18);
    mAlpha2_n  = data(19);
	mElastFlag = (int)data(20);
	mFlag      = (int)data(21);

	mEpsilon(0) = data(22);
	mEpsilon(1) = data(23);
	mEpsilon(2) = data(24);
	mEpsilon(3) = data(25);
	mEpsilon(4) = data(26);
	mEpsilon(5) = data(27);

	mEpsilon_n_p(0) = data(28);
	mEpsilon_n_p(1) = data(29);
	mEpsilon_n_p(2) = data(30);
	mEpsilon_n_p(3) = data(31);
	mEpsilon_n_p(4) = data(32);
	mEpsilon_n_p(5) = data(33);

	mBeta_n(0) = data(34);
	mBeta_n(1) = data(35);
	mBeta_n(2) = data(36);
	mBeta_n(3) = data(37);
	mBeta_n(4) = data(38);
	mBeta_n(5) = data(39);

	mState(0) = data(40);
	mState(1) = data(41);
	mState(2) = data(42);
	mState(3) = data(43);
	mState(4) = data(44);

	mCe  = mK*mIIvol + 2*mG*mIIdev;
    mCep = mCe;

	return 0;
}

void DruckerPrager::Print(OPS_Stream &s, int flag )
{
  s << "DruckerPrager" << endln;
}

