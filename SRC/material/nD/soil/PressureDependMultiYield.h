// $Revision: 1.22 $
// $Date: 2007-03-30 01:52:10 $
//>>>>>>> 1.7

// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/PressureDependMultiYield.h,v $
// Written: ZHY
// Created: August 2000


// Description: This file contains the class prototype for PressureDependMultiYield.
//
// What: "@(#) PressureDependMultiYield.h, revA"

#ifndef PressureDependMultiYield_h
#define PressureDependMultiYield_h

#include <NDMaterial.h>
#include "soil/SoilTensor6.h"
#include <Matrix.h>

class SoilYieldSurface;

class PressureDependMultiYield : public NDMaterial
{
public:
     // Initialization constructor
     PressureDependMultiYield (int tag, 
			       int nd,
						 double rho,
			       double refShearModul,
			       double refBulkModul,
			       double frictionAng,
			       double peakShearStra,
			       double refPress,
			       double pressDependCoe,
			       double phaseTransformAngle, 
			       double contractionParam1,
			       double dilationParam1,
			       double dilationParam2,
			       double liquefactionParam1,
			       double liquefactionParam2,
			       double liquefactionParam4,
			       int   numberOfYieldSurf = 20,
				   double * gredu = 0,
		           double e = 0.6,
			       double volLimit1 = 0.9,
			       double volLimit2 = 0.02,
			       double volLimit3 = 0.7,
			       double atm = 101.,
				   double cohesi = 0.1,
				   double hv = 0.,
				   double pv = 1.);

     // Default constructor
     PressureDependMultiYield ();

     // Copy constructor
     PressureDependMultiYield (const PressureDependMultiYield &);

     // Destructor: clean up memory storage space.
     virtual ~PressureDependMultiYield ();

     const char *getClassType(void) const {return "PressureDependMultiYield";};     
     double getRho(void) {return rhox[matN];} ;

     // Sets the values of the trial strain tensor.
     int setTrialStrain (const Vector &strain);

     // Sets the values of the trial strain and strain rate tensors.
     int setTrialStrain(const Vector &v, const Vector &r);

     int setTrialStrainIncr(const Vector &v);
     int setTrialStrainIncr(const Vector &v, const Vector &r);

     // Calculates current tangent stiffness.
     const Matrix &getTangent (void);
     const Matrix &getInitialTangent (void);
        
     void getBackbone (Matrix &);

     // Calculates the corresponding stress increment (rate), for a given strain increment. 
     const Vector &getStress (void);
     const Vector &getStrain (void);
     const Vector &getCommittedStress (void);
     const Vector &getStressToRecord (int numOutput); // Added by Alborz Ghofrani - UW
     const Vector &getCommittedStrain (void);

     // Plastic strain / equivalent plastic strain / plastic work, estimated at each
     // commit by decomposing the committed total strain with the model's current
     // secant moduli (see getSecantModuli). This model works directly in stress
     // space and has no intrinsic plastic strain state, so these are a
     // post-processing estimate, not an exact internal state variable.
     const Vector &getPlasticStrain (void);
     double getEquivalentPlasticStrain (void) {return equivalentPlasticStrain;}
     double getPlasticWork (void) {return plasticWork;}

     // Accepts the current trial strain values as being on the solution path, and updates 
     // all model parameters related to stress/strain states. Return 0 on success.
     int commitState (void);

     // Revert the stress/strain states to the last committed states. Return 0 on success.
     int revertToLastCommit (void);

     int revertToStart(void) {return 0;}

     // Return an exact copy of itself.
     NDMaterial *getCopy (void);

     // Return a copy of itself if "code"="PressureDependMultiYield", otherwise return null.
     NDMaterial *getCopy (const char *code);

     // Return the string "PressureDependMultiYield".
     const char *getType (void) const ;

     // Return ndm.
     int getOrder (void) const ;

     int sendSelf(int commitTag, Channel &theChannel);  
     int recvSelf(int commitTag, Channel &theChannel, 
		  FEM_ObjectBroker &theBroker);    
     Response *setResponse (const char **argv, int argc, OPS_Stream &s);
     int getResponse (int responseID, Information &matInformation);
     void Print(OPS_Stream &s, int flag =0);
     //void setCurrentStress(const Vector stress) { currentStress=SoilTensor(stress); }
     int setParameter(const char **argv, int argc, Parameter &param);
     int updateParameter(int responseID, Information &eleInformation);
    // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.    friend class PyLiq1;    friend class TzLiq1;
protected:

private:
  // user supplied 
	 static int matCount;
     static int matCapacity;  // length of the parameter arrays below
     static void reserveMaterials(int num);
     static int* ndmx;  //num of dimensions (2 or 3)
     static int* loadStagex;  //=0 if elastic; =1 or 2 if plastic
     static double* rhox;  //mass density
     static double* refShearModulusx;
     static double* refBulkModulusx;
     static double* frictionAnglex;
     static double* peakShearStrainx;
     static double* refPressurex;
     static double* cohesionx;
     static double* pressDependCoeffx;
     static int*    numOfSurfacesx;
     static double* phaseTransfAnglex; 
     static double* contractParam1x;
     static double* dilateParam1x;
     static double* dilateParam2x;
     static double* liquefyParam1x;
     static double* liquefyParam2x;
     static double* liquefyParam4x;
     static double* einitx;    //initial void ratio
     static double* volLimit1x;
     static double* volLimit2x;
     static double* volLimit3x;
     static double pAtm;
	 static double* Hvx;
	 static double* Pvx;

     // internal
     static double* residualPressx;
     static double* stressRatioPTx;
     static Matrix theTangent;
     
	 int matN;
     int e2p;
     SoilYieldSurface * theSurfaces; // NOTE: surfaces[0] is not used  
     SoilYieldSurface * committedSurfaces;  
     int    activeSurfaceNum;  
     int    committedActiveSurf;
     double modulusFactor;
	 double initPress;
     SoilTensor currentStress;
     SoilTensor trialStress;
     SoilTensor currentStrain;
     SoilTensor strainRate;
     static SoilTensor subStrainRate;

     // Plastic strain bookkeeping (see getPlasticStrain/getEquivalentPlasticStrain/getPlasticWork)
     SoilTensor currentPlasticStrain;
     double equivalentPlasticStrain;
     double plasticWork;
     void getSecantModuli(double &G, double &K);

     double pressureD;
     SoilTensor reversalStress;
     int onPPZ; //=-1 never reach PPZ before; =0 below PPZ; =1 on PPZ; =2 above PPZ
     double strainPTOcta;
     double PPZSize;
     double cumuDilateStrainOcta;
     double maxCumuDilateStrainOcta;
     double cumuTranslateStrainOcta;
     double prePPZStrainOcta;
     double oppoPrePPZStrainOcta;
     static SoilTensor trialStrain;
     SoilTensor PPZPivot;
     SoilTensor PPZCenter;
     SoilTensor lockStress;

     double pressureDCommitted;
     SoilTensor reversalStressCommitted;
     int onPPZCommitted;
     double PPZSizeCommitted;
     double cumuDilateStrainOctaCommitted;
     double maxCumuDilateStrainOctaCommitted;
     double cumuTranslateStrainOctaCommitted;
     double prePPZStrainOctaCommitted;
     double oppoPrePPZStrainOctaCommitted;
     SoilTensor PPZPivotCommitted;
     SoilTensor PPZCenterCommitted;
     SoilTensor lockStressCommitted;
     static SoilVec6 workV6;
     static SoilTensor workT2V;
	 double maxPress;

     // trialStress as returned by getStress() in 3D (wraps the data of trialStress)
     Vector trialStressVector;

     // getStress() integrates a trial strain once: the result stays valid until the
     // strain, the committed state or a (shared) material parameter changes.
     bool stressIsCurrent;
     bool trialStrainPending;  // setTrialStrain called, stress not yet integrated
     long stressParamVersion;
     static long paramVersion;
     void integrateStress(void);

     // theSurfaces[i] == committedSurfaces[i] for i > numSurfacesMoved
     int numSurfacesMoved;
     
     void elast2Plast(void);
     // Called by constructor
     void setUpSurfaces(double *);  
     double yieldFunc(const SoilTensor & stress, const SoilYieldSurface * surfaces, 
		      int surface_num);
     void deviatorScaling(SoilTensor & stress, const SoilYieldSurface * surfaces, 
			  int surfaceNum);
     void initSurfaceUpdate(void);
     void initStrainUpdate(void);

     // Return num_strain_subincre
     int setSubStrainRate(void);
     int isLoadReversal(const SoilTensor &);
     int isCriticalState(const SoilTensor & stress);
     void getContactStress(SoilTensor &contactStress);
     void getSurfaceNormal(const SoilTensor & stress, SoilTensor &normal); 
     double getModulusFactor(SoilTensor & stress);
     void updatePPZ(const SoilTensor & stress);
     void PPZTranslation(const SoilTensor & contactStress);
     double getPPZLimits(int which, const SoilTensor & contactStress);
     double getPlasticPotential(const SoilTensor & stress, const SoilTensor & surfaceNormal);
     void setTrialStress(SoilTensor & stress); 
     double getLoadingFunc(const SoilTensor & contact, const SoilTensor & surfaceNormal,
			   double & plasticPotential,int crossedSurface);
     //return 1 if stress locked; o/w return 0.
     int stressCorrection(int crossedSurface);
     void updateActiveSurface(void);
     void updateInnerSurface(void);

     // Return 1 if crossing the active surface; return 0 o/w
     int  isCrossingNextSurface(void);  
};

#endif
