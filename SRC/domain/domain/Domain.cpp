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
                                                                        
// $Revision: 1.61 $
// $Date: 2010-09-16 00:07:11 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/domain/Domain.cpp,v $
                                                                        
// Written: fmk 
//
// Purpose: This file contains the class definition for Domain
// Domain is a container class. The class is responsible for holding
// and providing access to the Elements, Nodes, LoadCases, SP_Constraints 
// and MP_Constraints. These objects are all added to the Domain by a 
// ModelBuilder.
//
// What: "@(#) Domain.C, revA"

#include <stdlib.h>
#include <math.h>

#include <OPS_Globals.h>
#include <Domain.h>
#include <DummyStream.h>
#include <profiler/ProfilerMacros.h>  // Ladruno (40b): elem.update deep timing
#include <profiler/Profiler.h>        // Ladruno WP-107: deep() gate, H6 refusal
#include <LadrunoThreads.h>           // Ladruno WP-107: the one thread-count knob
#include <vector>                     // Ladruno WP-107: the loop-A snapshot (H3)
#include <Ladruno_mutation.h>         // Ladruno WP-306 (#1301): the RSTSILENT mutant gate (H5)

#include <ElementIter.h>
#include <NodeIter.h>
#include <ElementalLoadIter.h>
#include <NodalLoadIter.h>
#include <Element.h>
#include <Node.h>
#include <SP_Constraint.h>
#include <Pressure_Constraint.h>
#include <MP_Constraint.h>
#include <EQ_Constraint.h>
#include <NodalLoad.h>
#include <ElementalLoad.h>
#include <LoadPattern.h>
#include <Parameter.h>
#include <Response.h>

#include <MapOfTaggedObjects.h>
#include <MapOfTaggedObjectsIter.h>

#include <SingleDomEleIter.h>
#include <SingleDomNodIter.h>
#include <SingleDomSP_Iter.h>
#include <SingleDomPC_Iter.h>
#include <SingleDomMP_Iter.h>
#include <SingleDomEQ_Iter.h>
#include <LoadPatternIter.h>
#include <SingleDomAllSP_Iter.h>
#include <SingleDomParamIter.h>

#include <UniaxialMaterial.h>
#include <NDMaterial.h>
#include <SectionForceDeformation.h>
#include <CrdTransf.h>

#include <Vertex.h>
#include <Matrix.h>
#include <Graph.h>
#include <Recorder.h>
#include <classTags.h>   // Ladruno WP-196: recorder scope names
#include <MeshRegion.h>
#include <LadrunoContactDomain.h>   // Ladruno: ADR-39
#include <LadrunoPorousOverlay.h>   // Ladruno: ADR-73
#include <LadrunoEnergyChannels.h>  // Ladruno: ADR-69/72 — energy-channel reset on wipe
#include <LadrunoMaterialStatus.h>  // Ladruno: WP-99 (F7) — commit-time refusal seam
#include <Analysis.h>
#include <FE_Datastore.h>
#include <FEM_ObjectBroker.h>

#include <DomainModalProperties.h>
#include <RelativeMassDamping.h>  // Ladruno (relativeMassDamping)

// Ladruno WP-209: flag bit OR-ed into domainData(17) (the contact-definitions size,
// always far below 2^30) when setLoadConstant is active; see Domain::sendSelf.
static const int LADRUNO_DOMAIN_LOADCONST_BIT = 1 << 30;

//
// global variables
//

Domain       *ops_TheActiveDomain = 0;
double        ops_Dt = 0.0;
bool          ops_InitialStateAnalysis = false;
int           ops_Creep = 0;

// Ladruno (apeGmsh #2619): fold one element return code into the running code
// of Domain::update WITHOUT summing. Upstream wrote `ok += theEle->update()`,
// and the summing hosts (Tri31, FourNodeQuad, LadrunoQuad, ...) did the same
// over their points, so the model-wide result was the integer sum of every
// point's code. With LADRUNO_MATERIAL_REFUSED = -33086 that sum passes INT_MIN
// at 64,907 refusing points in one update (about 16k fully refusing quads) and
// wraps to a POSITIVE value, which the integrators' `< 0` checks accept: a
// refusal became a silently accepted step. The fold keeps the most negative
// code seen (so the sentinel survives as itself when it is the only code), and
// a positive code only when nothing negative has been seen; it never wraps.
static inline void
ladrunoKeepWorstCode(int &acc, int rc)
{
  if (rc != 0 && (acc == 0 || rc < acc))
    acc = rc;
}

Domain::Domain()
:theRecorders(0), numRecorders(0),
 currentTime(0.0), committedTime(0.0), dT(0.0), currentGeoTag(0),
 hasDomainChangedFlag(false), theDbTag(0), lastGeoSendTag(-1),
 dbEle(0), dbNod(0), dbSPs(0), dbPCs(0), dbMPs(0), dbEQs(0), dbLPs(0), dbParam(0),
 dbContact(0),   // Ladruno: ADR-78 P2
 eleGraphBuiltFlag(false),  nodeGraphBuiltFlag(false), theNodeGraph(0), 
 theElementGraph(0), 
 theRegions(0), numRegions(0), commitTag(0), initBounds(true), resetBounds(false),
 theBounds(6), theEigenvalues(0), theEigenvalueSetTime(0), 
 theModalProperties(0),
 theModalDampingFactors(0), inclModalMatrix(false),
 lastChannel(0),
 paramIndex(0), paramSize(0), numParameters(0),
 theContactDomain(0), contactAugmenting(false), m_loadConstActive(false)   // Ladruno: ADR-39 + D1 + WP-209
{
  
    // init the arrays for storing the domain components
    theElements = new MapOfTaggedObjects();
    theNodes    = new MapOfTaggedObjects();
    theSPs      = new MapOfTaggedObjects();
    thePCs      = new MapOfTaggedObjects();
    theMPs      = new MapOfTaggedObjects();    
    theEQs      = new MapOfTaggedObjects();    
    theLoadPatterns = new MapOfTaggedObjects();
    theParameters   = new MapOfTaggedObjects();

    // init the iters    
    theEleIter = new SingleDomEleIter(theElements);    
    theNodIter = new SingleDomNodIter(theNodes);
    theSP_Iter = new SingleDomSP_Iter(theSPs);
    thePC_Iter = new SingleDomPC_Iter(thePCs);
    theMP_Iter = new SingleDomMP_Iter(theMPs);
    theEQ_Iter = new SingleDomEQ_Iter(theEQs);
    theLoadPatternIter = new LoadPatternIter(theLoadPatterns);
    allSP_Iter = new SingleDomAllSP_Iter(*this);
    theParamIter = new SingleDomParamIter(theParameters);
    
    // check that there was space to create the data structures    
    if (theElements ==0 || theNodes == 0 || 
	theSPs == 0 || theMPs == 0 || thePCs == 0 || theEQs == 0 ||
	theEleIter == 0 || theNodIter == 0 || 
	theMP_Iter == 0 || theSP_Iter == 0 || thePC_Iter == 0 || theEQ_Iter == 0 ||
	theLoadPatterns == 0 || theLoadPatternIter == 0 ||
	theParameters == 0) {	

      opserr << "Domain::Domain() - out of memory\n";
      exit(-1);
    }
    
    theBounds(0) = 0;
    theBounds(1) = 0;
    theBounds(2) = 0;
    theBounds(3) = 0;
    theBounds(4) = 0;    
    theBounds(5) = 0;            
}


Domain::Domain(int numNodes, int numElements, int numSPs, int numMPs, int numEQs,
	       int numLoadPatterns)
:theRecorders(0), numRecorders(0),
 currentTime(0.0), committedTime(0.0), dT(0.0), currentGeoTag(0),
 hasDomainChangedFlag(false), theDbTag(0), lastGeoSendTag(-1),
 dbEle(0), dbNod(0), dbSPs(0), dbPCs(0), dbMPs(0), dbEQs(0), dbLPs(0), dbParam(0),
 dbContact(0),   // Ladruno: ADR-78 P2
 eleGraphBuiltFlag(false), nodeGraphBuiltFlag(false), theNodeGraph(0), 
 theElementGraph(0),
 theRegions(0), numRegions(0), commitTag(0), initBounds(true), resetBounds(false),
 theBounds(6), theEigenvalues(0), theEigenvalueSetTime(0), 
 theModalProperties(0),
 theModalDampingFactors(0), inclModalMatrix(false),
 lastChannel(0), paramIndex(0), paramSize(0), numParameters(0),
 theContactDomain(0), contactAugmenting(false), m_loadConstActive(false)   // Ladruno: ADR-39 + D1 + WP-209
{
    // init the arrays for storing the domain components
    theElements = new MapOfTaggedObjects();
    theNodes    = new MapOfTaggedObjects();
    theSPs      = new MapOfTaggedObjects();
    thePCs      = new MapOfTaggedObjects();
    theMPs      = new MapOfTaggedObjects();    
    theEQs      = new MapOfTaggedObjects();    
    theLoadPatterns = new MapOfTaggedObjects();
    theParameters   = new MapOfTaggedObjects();
    
    // init the iters
    theEleIter = new SingleDomEleIter(theElements);    
    theNodIter = new SingleDomNodIter(theNodes);
    theSP_Iter = new SingleDomSP_Iter(theSPs);
    thePC_Iter = new SingleDomPC_Iter(thePCs);
    theMP_Iter = new SingleDomMP_Iter(theMPs);
    theEQ_Iter = new SingleDomEQ_Iter(theEQs);
    theLoadPatternIter = new LoadPatternIter(theLoadPatterns);
    allSP_Iter = new SingleDomAllSP_Iter(*this);
    theParamIter = new SingleDomParamIter(theParameters);
    
    // check that there was space to create the data structures    
    if (theElements ==0 || theNodes == 0 || 
	theSPs == 0 || theMPs == 0 || thePCs == 0 || theEQs == 0 ||
	theEleIter == 0 || theNodIter == 0 || 
	theMP_Iter == 0 || theSP_Iter == 0 || thePC_Iter == 0 || theEQ_Iter == 0 ||
	theLoadPatterns == 0 || theLoadPatternIter == 0 ||
	theParameters == 0) {	

	opserr << ("Domain::Domain(int, int, ...) - out of memory\n");
    }
    
    theBounds(0) = 0;
    theBounds(1) = 0;
    theBounds(2) = 0;
    theBounds(3) = 0;
    theBounds(4) = 0;    
    theBounds(5) = 0;            
}


Domain::Domain(TaggedObjectStorage &theNodesStorage,
	       TaggedObjectStorage &theElementsStorage,
	       TaggedObjectStorage &theMPsStorage,
	       TaggedObjectStorage &theSPsStorage,
	       TaggedObjectStorage &theEQsStorage,
	       TaggedObjectStorage &theLoadPatternsStorage)
:theRecorders(0), numRecorders(0),
 currentTime(0.0), committedTime(0.0), dT(0.0), currentGeoTag(0),
 hasDomainChangedFlag(false), theDbTag(0), lastGeoSendTag(-1),
 dbEle(0), dbNod(0), dbSPs(0), dbPCs(0), dbMPs(0), dbEQs(0), dbLPs(0), dbParam(0),
 dbContact(0),   // Ladruno: ADR-78 P2
 eleGraphBuiltFlag(false), nodeGraphBuiltFlag(false), theNodeGraph(0), 
 theElementGraph(0), 
 theElements(&theElementsStorage),
 theNodes(&theNodesStorage),
 theSPs(&theSPsStorage),
 theMPs(&theMPsStorage), 
 theEQs(&theEQsStorage), 
 theLoadPatterns(&theLoadPatternsStorage),
 theRegions(0), numRegions(0), commitTag(0), initBounds(true), resetBounds(false),
 theBounds(6), theEigenvalues(0), theEigenvalueSetTime(0), 
 theModalProperties(0),
 theModalDampingFactors(0), inclModalMatrix(false),
 lastChannel(0),paramIndex(0), paramSize(0), numParameters(0),
 theContactDomain(0), contactAugmenting(false), m_loadConstActive(false)   // Ladruno: ADR-39 + D1 + WP-209
{
    // init the arrays for storing the domain components
    thePCs      = new MapOfTaggedObjects();

    // init the iters    
    theEleIter = new SingleDomEleIter(theElements);    
    theNodIter = new SingleDomNodIter(theNodes);
    theSP_Iter = new SingleDomSP_Iter(theSPs);
    thePC_Iter = new SingleDomPC_Iter(thePCs);
    theMP_Iter = new SingleDomMP_Iter(theMPs);
    theEQ_Iter = new SingleDomEQ_Iter(theEQs);
    theLoadPatternIter = new LoadPatternIter(theLoadPatterns);
    allSP_Iter = new SingleDomAllSP_Iter(*this);
    theParameters   = new MapOfTaggedObjects();    
    theParamIter = new SingleDomParamIter(theParameters);

    // check that the containers are empty
    if (theElements->getNumComponents() != 0 ||
	theNodes->getNumComponents() != 0 ||
	theSPs->getNumComponents() != 0 ||
	theMPs->getNumComponents() != 0 ||
	theEQs->getNumComponents() != 0 ||
	theLoadPatterns->getNumComponents() != 0 ) {

	opserr << ("Domain::Domain(&, & ...) - out of memory\n");	
    }    	
	
    // check that there was space to create the data structures    
    if (theElements ==0 || theNodes == 0 || 
	theSPs == 0 || theMPs == 0 || thePCs == 0 || theEQs == 0 ||
	theEleIter == 0 || theNodIter == 0 ||
	theMP_Iter == 0 || theSP_Iter == 0 || thePC_Iter == 0 || theEQ_Iter == 0 ||
	theLoadPatterns == 0 || theLoadPatternIter == 0) { 
    
	opserr << "FATAL Domain::Domain(TaggedObjectStorage, ...) - ";
	opserr << "Ran out of memory\n";
	exit(-1);
    }    
    
    theBounds(0) = 0;
    theBounds(1) = 0;
    theBounds(2) = 0;
    theBounds(3) = 0;
    theBounds(4) = 0;    
    theBounds(5) = 0;            
}    



Domain::Domain(TaggedObjectStorage &theStorage)
:theRecorders(0), numRecorders(0),
 currentTime(0.0), committedTime(0.0), dT(0.0), currentGeoTag(0),
 hasDomainChangedFlag(false), theDbTag(0), lastGeoSendTag(-1),
 dbEle(0), dbNod(0), dbSPs(0), dbPCs(0), dbMPs(0), dbEQs(0), dbLPs(0), dbParam(0),
 dbContact(0),   // Ladruno: ADR-78 P2
 eleGraphBuiltFlag(false), nodeGraphBuiltFlag(false), theNodeGraph(0), 
 theElementGraph(0), 
 theRegions(0), numRegions(0), commitTag(0),initBounds(true), resetBounds(false),
 theBounds(6), theEigenvalues(0), theEigenvalueSetTime(0), 
 theModalProperties(0),
 theModalDampingFactors(0), inclModalMatrix(false),
 lastChannel(0),paramIndex(0), paramSize(0), numParameters(0),
 theContactDomain(0), contactAugmenting(false), m_loadConstActive(false)   // Ladruno: ADR-39 + D1 + WP-209
{
    // init the arrays for storing the domain components
    theStorage.clearAll(); // clear the storage just in case populated
    theElements = &theStorage;
    theNodes    = theStorage.getEmptyCopy();
    theSPs      = theStorage.getEmptyCopy();
    thePCs      = theStorage.getEmptyCopy();
    theMPs      = theStorage.getEmptyCopy();
    theEQs      = theStorage.getEmptyCopy();
    theLoadPatterns = theStorage.getEmptyCopy();    
    theParameters   = theStorage.getEmptyCopy();    

    // init the iters    
    theEleIter = new SingleDomEleIter(theElements);    
    theNodIter = new SingleDomNodIter(theNodes);
    theSP_Iter = new SingleDomSP_Iter(theSPs);
    thePC_Iter = new SingleDomPC_Iter(thePCs);
    theMP_Iter = new SingleDomMP_Iter(theMPs);
    theEQ_Iter = new SingleDomEQ_Iter(theEQs);
    theLoadPatternIter = new LoadPatternIter(theLoadPatterns);
    allSP_Iter = new SingleDomAllSP_Iter(*this);
    theParamIter = new SingleDomParamIter(theParameters);

    // check that there was space to create the data structures    
    if (theElements ==0 || theNodes == 0 || 
	theSPs == 0 || theMPs == 0 || thePCs == 0 || theEQs == 0 ||
	theEleIter == 0 || theNodIter == 0 ||
	theMP_Iter == 0 || theSP_Iter == 0 || thePC_Iter == 0 || theEQ_Iter == 0 ||
	theLoadPatterns == 0 || theLoadPatternIter == 0 ||
	theParameters == 0) { 
	
	opserr << ("Domain::Domain(ObjectStorage &) - out of memory\n");	
    }
    
    theBounds(0) = 0;
    theBounds(1) = 0;
    theBounds(2) = 0;
    theBounds(3) = 0;
    theBounds(4) = 0;    
    theBounds(5) = 0;            

    dbEle =0; dbNod =0; dbSPs =0; dbPCs = 0; dbMPs =0; dbEQs = 0; dbLPs = 0; dbParam = 0;
    dbContact = 0;   // Ladruno: ADR-78 P2
}


// ~Domain();    
//	destructor, this calls delete on all components of the model,
//	i.e. calls delete on all that is added to the model.
//	WARNING: if 3rd constructor, TaggedObjectStorage objects passed 
//      must have been created with new and nowhere else must the
//      destructor be called.

Domain::~Domain()
{
  // delete the objects in the domain
  this->Domain::clearAll();

  // delete all the storage objects
  // SEGMENT FAULT WILL OCCUR IF THESE OBJECTS WERE NOT CONSTRUCTED
  // USING NEW
  
  if (theElements != 0)
    delete theElements;    
  
  if (theNodes != 0)
    delete theNodes;
  
  if (theSPs != 0)
    delete theSPs;

  if (thePCs != 0)
    delete thePCs;
  
  if (theMPs != 0)
    delete theMPs;
  
  if (theEQs != 0)
    delete theEQs;
  
  if (theLoadPatterns != 0)
    delete theLoadPatterns;

  if (theParameters != 0)
    delete theParameters;

  if (paramIndex != 0)
    delete [] paramIndex;
  
  if (theEleIter != 0)
    delete theEleIter;
  
  if (theNodIter != 0)
    delete theNodIter;
  
  if (theSP_Iter != 0)
    delete theSP_Iter;

  if (thePC_Iter != 0)
    delete thePC_Iter;
  
  if (theMP_Iter != 0)
    delete theMP_Iter;
  
  if (theEQ_Iter != 0)
    delete theEQ_Iter;
  
  if (allSP_Iter != 0)
    delete allSP_Iter;
  
  if (theParamIter != 0)
    delete theParamIter;

  if (theEigenvalues != 0)
    delete theEigenvalues;

  if (theModalProperties != 0)
    delete theModalProperties;

  if (theLoadPatternIter != 0)
      delete theLoadPatternIter;

  if (theModalDampingFactors != 0)
    delete theModalDampingFactors;
  
  int i;
  for (i=0; i<numRecorders; i++) 
    if (theRecorders[i] != 0)
      delete theRecorders[i];
  
  if (theRecorders != 0) {
    delete [] theRecorders;
    theRecorders = 0;
  }
  
  for (i=0; i<numRegions; i++)  
    delete theRegions[i];
  
  if (theRegions != 0) {
    delete [] theRegions;
    theRegions = 0;
  }

  // Ladruno (ADR-39): delete the owned contact engine
  if (theContactDomain != 0) {
    delete theContactDomain;
    theContactDomain = 0;
  }

  theRecorders = 0;
  numRecorders = 0;
}


// void addElement(Element *);
//	Method to add an element to the model.


bool
Domain::addElement(Element *element)
{
  int eleTag = element->getTag();
  ops_TheActiveElement = element;

  // check all the elements nodes exist in the domain
  const ID &nodes = element->getExternalNodes();
  int numDOF = 0;
  for (int i=0; i<nodes.Size(); i++) {
      int nodeTag = nodes(i);
      Node *nodePtr = this->getNode(nodeTag);
      if (nodePtr == 0) {
	opserr << "WARNING Domain::addElement - In element " << eleTag;
	  opserr << "\n no Node " << nodeTag << " exists in the domain\n";
	  return false;
      }
      numDOF += nodePtr->getNumberDOF();
  }   

  // check if an Element with a similar tag already exists in the Domain
  TaggedObject *other = theElements->getComponentPtr(eleTag);
  if (other != 0) {
    opserr << "Domain::addElement - element with tag " << eleTag << " already exists in model\n"; 
    return false;
  }

  // add the element to the container object for the elements
  bool result = theElements->addComponent(element);
  if (result == true) {
    element->setDomain(this);
    element->update();
    // finally check the ele has correct number of dof
#ifdef _G3DEBUG
    if (numDOF != element->getNumDOF()) { 
      
      opserr << "Domain::addElement - element " << eleTag << " - #DOF does not match with number at nodes\n";
      theElements->removeComponent(eleTag);
      return false;
    }
#endif      
    // mark the Domain as having been changed
    this->domainChange();
    ladrunoEleGeneration++;   // Ladruno WP-107 red-team S3: re-announce the audit
  } else 
    opserr << "Domain::addElement - element " << eleTag << "could not be added to container\n";      

  return result;
}



// void addNode(Node *);
//	Method to add a Node to the model.

bool
Domain::addNode(Node * node)
{
  int nodTag = node->getTag();

  TaggedObject *other = theNodes->getComponentPtr(nodTag);
  if (other != 0) {
    opserr << "Domain::addNode - node with tag " << nodTag << " already exists in model\n"; 
    return false;
  }
  
  bool result = theNodes->addComponent(node);
  if (result == true) {
      node->setDomain(this);
      this->domainChange();

      if (!resetBounds) {
          // see if the physical bounds are changed
          // note this assumes 0,0,0,0,0,0 as startup min,max values
          const Vector& crds = node->getCrds();
          int dim = crds.Size();
          if (initBounds) {
              if (dim >= 1) {
                  double x = crds(0);
                  theBounds(0) = x;
                  theBounds(3) = x;
              }
              if (dim >= 2) {
                  double y = crds(1);
                  theBounds(1) = y;
                  theBounds(4) = y;
              }
              if (dim == 3) {
                  double z = crds(2);
                  theBounds(2) = z;
                  theBounds(5) = z;
              }
              initBounds = false;
          }
          else {
              if (dim >= 1) {
                  double x = crds(0);
                  if (x < theBounds(0)) theBounds(0) = x;
                  if (x > theBounds(3)) theBounds(3) = x;
              }
              if (dim >= 2) {
                  double y = crds(1);
                  if (y < theBounds(1)) theBounds(1) = y;
                  if (y > theBounds(4)) theBounds(4) = y;
              }
              if (dim == 3) {
                  double z = crds(2);
                  if (z < theBounds(2)) theBounds(2) = z;
                  if (z > theBounds(5)) theBounds(5) = z;
              }
          }
      }
  } else
    opserr << "Domain::addNode - node with tag " << nodTag << "could not be added to container\n";

  return result;
}


// void addSP_Constraint(SP_Constraint *);
//	Method to add a constraint to the model.
//

bool
Domain::addSP_Constraint(SP_Constraint *spConstraint)
{
  //#ifdef _G3DEBUG    
    // check the Node exists in the Domain
    int nodeTag = spConstraint->getNodeTag();
    int dof = spConstraint->getDOF_Number();

    Node *nodePtr = this->getNode(nodeTag);
    if (nodePtr == 0) {
      opserr << "Domain::addSP_Constraint - cannot add as node node with tag" <<
	nodeTag << "does not exist in model\n";       	
      return false;
    }

    // check that the DOF specified exists at the Node
    int numDOF = nodePtr->getNumberDOF();
    if (numDOF < dof) {
	opserr << "Domain::addSP_Constraint - cannot add as node with tag" << 
	  nodeTag << "does not have associated constrained DOF\n"; 
	return false;
    }      
    // #endif

    // check if an existing SP_COnstraint exists for that dof at the node
    bool found = false;
    SP_ConstraintIter &theExistingSPs = this->getSPs();
    SP_Constraint *theExistingSP = 0;
    while ((found == false) && ((theExistingSP = theExistingSPs()) != 0)) {
      int spNodeTag = theExistingSP->getNodeTag();
      int spDof = theExistingSP->getDOF_Number();
      if (nodeTag == spNodeTag && spDof == dof) {
	found = true;
      }
    }
    
    if (found == true) {
	opserr << "Domain::addSP_Constraint - cannot add as node already constrained in that dof by existing SP_Constraint\n";
	spConstraint->Print(opserr);
	return false;
    }

  // check that no other object with similar tag exists in model
  int tag = spConstraint->getTag();
  TaggedObject *other = theSPs->getComponentPtr(tag);
  if (other != 0) {
    opserr << "Domain::addSP_Constraint - cannot add as constraint with tag " << 
      tag << " already exists in model\n";             
    spConstraint->Print(opserr);

    return false;
  }
  
  bool result = theSPs->addComponent(spConstraint);
  if (result == false) {
      opserr << "Domain::addSP_Constraint - cannot add constraint with tag" << 
	tag << "to the container\n";             
      return false;
  } 

  spConstraint->setDomain(this);
  this->domainChange();  

  return true;
}

// void addPressure_Constraint(Pressure_Constraint *);
//	Method to add a constraint to the model.
//

bool
Domain::addPressure_Constraint(Pressure_Constraint *pConstraint)
{
#ifdef _G3DEBUG    
    // check the Node exists in the Domain
    int nodeTag = pConstraint->getTag();
    Node *nodePtr = this->getNode(nodeTag);
    if (nodePtr == 0) {
        opserr << "Domain::addPressure_Constraint - cannot add as node with tag";
        opserr << nodeTag << "does not exist in model\n";
        return false;
    }
#endif

    // check that no other object with similar tag exists in model
    int tag = pConstraint->getTag();
    TaggedObject *other = thePCs->getComponentPtr(tag);
    if (other != 0) {
        opserr << "Domain::addPressure_Constraint - cannot add as constraint with tag";
        opserr << tag << " already exists in model\n";             
        return false;
    }
  
    bool result = thePCs->addComponent(pConstraint);
    if (result == false) {
        opserr << "Domain::addPressure_Constraint - cannot add constraint with tag";
        opserr << tag << "to the container\n";
        return false;
    } 

    pConstraint->setDomain(this);
    this->domainChange();  

    return true;
}


int
Domain::addSP_Constraint(int axisDirn, double axisValue, 
			 const ID &fixityConditions, double tol)
{
  if (axisDirn < 0)
    return -1;

  NodeIter &theNodes = this->getNodes();
  Node *theNode;
  int numAddedSPs = 0;
  // for each node in the domain
  while ((theNode = theNodes()) != 0) {
    const Vector &theCrds = theNode->getCrds();
    int sizeCrds = theCrds.Size();
    int numDOF = theNode->getNumberDOF();
    int nodeTag = theNode->getTag();

    // check it has crds in axis specified
    if (axisDirn < sizeCrds) {
      double nodeCrdDirn = theCrds(axisDirn);

      // check if coordinate is within tol of value given
      if (fabs(nodeCrdDirn-axisValue) <= tol) {

	// foreach dof to be constrained create 
	for (int i=0; i<fixityConditions.Size(); i++) {
	  if ((i < numDOF) && (fixityConditions(i) == 1)) {

	    // check if an existing SP_COnstraint exists for that dof at the node
	    bool found = false;
	    SP_ConstraintIter &theExistingSPs = this->getSPs();
	    SP_Constraint *theExistingSP = 0;
	    while ((found == false) && ((theExistingSP = theExistingSPs()) != 0)) {
	      int spNodeTag = theExistingSP->getNodeTag();
	      int dof = theExistingSP->getDOF_Number();
	      if (nodeTag == spNodeTag && i == dof) {
		found = true;
	      }
	    }
	    
	    // if no sp constraint, create one and ass it
	    if (found == false) {

	      SP_Constraint *theSP = new SP_Constraint(nodeTag, i, 0.0, true);
	      
	      if (this->addSP_Constraint(theSP) == false) {
		opserr << "WARNING could not add SP_Constraint to domain for node " << theNode->getTag();
		delete theSP;
	      } else {
		numAddedSPs++;
	      }
	    } else {
	      ; // opserr << "Domain::addSP(AXIS) - constraint exists at node\n";
	    }
	  }
	}
      }
    }
  }
  this->domainChange();
  return numAddedSPs;
}


// void addMP_Constraint(MP_Constraint *);
//	Method to add a constraint to the model.
//

bool
Domain::addMP_Constraint(MP_Constraint *mpConstraint)
{
//#ifdef _G3DEBUG
    // perform the checks
    int nodeConstrained = mpConstraint->getNodeConstrained();
    Node *nodePtr = this->getNode(nodeConstrained);
    if (nodePtr == 0) {
      opserr << "Domain::addMP_Constraint -cannot add as constrained node with tag" <<
	nodeConstrained << "does not exist in model\n";       		
      return false;
    }
    
    int nodeRetained = mpConstraint->getNodeRetained();      
    nodePtr = this->getNode(nodeRetained);
    if (nodePtr == 0) {
      opserr << "Domain::addMP_Constraint - cannot add as retained node with tag" <<
	nodeRetained << "does not exist in model\n"; 	
      
      return false;
    }      
    // MISSING CODE
    //#endif

  // check that no other object with similar tag exists in model
  int tag = mpConstraint->getTag();
  TaggedObject *other = theMPs->getComponentPtr(tag);
  if (other != 0) {
    opserr << "Domain::addMP_Constraint - cannot add as constraint with tag" <<
      tag << " already exists in model";             
			      
    return false;
  }
  
  bool result = theMPs->addComponent(mpConstraint);
  if (result == true) {
      mpConstraint->setDomain(this);
      this->domainChange();
  } else
    opserr << "Domain::addMP_Constraint - cannot add constraint with tag" << 
      tag << "to the container\n";                   
  
  return result;
}

bool
Domain::addEQ_Constraint(EQ_Constraint *eqConstraint)
{
//#ifdef _G3DEBUG
    // perform the checks
    int nodeConstrained = eqConstraint->getNodeConstrained();
    Node *nodePtr = this->getNode(nodeConstrained);
    if (nodePtr == 0) {
      opserr << "Domain::addEQ_Constraint -cannot add as constrained node with tag" <<
	nodeConstrained << "does not exist in model\n";       		
      return false;
    }
    
    const ID& nodeRetained = eqConstraint->getNodeRetained();      
    for (int i = 0; i < nodeRetained.Size(); ++i) {
      nodePtr = this->getNode(nodeRetained(i));
      if (nodePtr == 0) {
        opserr << "Domain::addEQ_Constraint - cannot add as retained node with tag" <<
          nodeRetained << "does not exist in model\n"; 	
        return false;
      }      
    }
    
//#endif

  // check that no other object with similar tag exists in model
  int tag = eqConstraint->getTag();
  TaggedObject *other = theEQs->getComponentPtr(tag);
  if (other != 0) {
    opserr << "Domain::addEQ_Constraint - cannot add as constraint with tag" <<
      tag << " already exists in model";             
			      
    return false;
  }
  
  bool result = theEQs->addComponent(eqConstraint);
  if (result == true) {
      eqConstraint->setDomain(this);
      this->domainChange();
  } else
    opserr << "Domain::addEQ_Constraint - cannot add constraint with tag" << 
      tag << "to the container\n";                   
  
  return result;
}

bool 
Domain::addLoadPattern(LoadPattern *load)
{
    // first check if a load pattern with a similar tag exists in model
    int tag = load->getTag();
    TaggedObject *other = theLoadPatterns->getComponentPtr(tag);
    if (other != 0) {
      opserr << "Domain::addLoadPattern - cannot add as LoadPattern with tag" <<
	tag << " already exists in model\n";             
				
      return false;
    }    

    int numSPs = 0;
    SP_Constraint *theSP_Constraint;
    SP_ConstraintIter &theSP_Constraints = load->getSPs();
    while ((theSP_Constraint = theSP_Constraints()) != 0)
      numSPs++;
    
    // now we add the load pattern to the container for load patterns
    bool result = theLoadPatterns->addComponent(load);
    if (result == true) {
	load->setDomain(this);
	if (numSPs > 0)
	  this->domainChange();
    }
    else 
      opserr << "Domain::addLoadPattern - cannot add LoadPattern with tag" <<
	tag << "to the container\n";                   	

    return result;
}    

bool
Domain::addParameter(Parameter *theParam)
{
  int paramTag = theParam->getTag();

  // Commenting out bc setDomain is done below for all parameters -- MHS
  // We need to be able to have tag=0 for parameters just like nodes, elements, etc.
  //if (paramTag == 0) {
  //  // don't add it .. just invoke setDomain on the parameter
  //  theParam->setDomain(this);
  //  return true;
  //}

  // check if a Parameter with a similar tag already exists in the Domain
  TaggedObject *other = theParameters->getComponentPtr(paramTag);
  if (other != 0) {
    opserr << "Domain::addParameter - parameter with tag " << paramTag << " already exists in model\n"; 
    return false;
  }

  // add the param to the container object for the parameters
  bool result = theParameters->addComponent(theParam);

  if (result == false) {
    opserr << "Domain::addParameter - parameter " << paramTag << "could not be added to container\n";
    theParam->setDomain(this);
    return result;
  }

  // mark the Domain as having been changed
  //    this->domainChange();
  
  // Array is full or empty
  if (numParameters == paramSize) {
    
    // Increase size and allocate new array
    paramSize += paramSize_grow;
    int *tmp_paramIndex = new int[paramSize];
    
    // Copy values from old array to new
    for (int i = 0; i < numParameters; i++)
      tmp_paramIndex[i] = paramIndex[i];
    
    // Get rid of old array
    delete [] paramIndex;
    
    // Set pointer to new array
    paramIndex = tmp_paramIndex;
  }

  // Add to index
  paramIndex[numParameters] = paramTag;
  theParam->setGradIndex(numParameters);
  numParameters++;    

  if (strcmp(theParam->getType(),"FEModel") != 0) {
    //theParam->setGradIndex(-1);
  }

  theParam->setDomain(this);
  return result;
}

bool
Domain::addSP_Constraint(SP_Constraint *spConstraint, int pattern)
{
#ifdef _G3DEBUG
    // check the Node exists in the Domain
    int nodeTag = spConstraint->getNodeTag();
    Node *nodePtr = this->getNode(nodeTag);
    if (nodePtr == 0) {
      opserr << "Domain::addSP_Constraint - cannot add as node with tag" <<
	nodeTag << "does not exist in model\n";
	return false;
    }

    // check that the DOF specified exists at the Node
    int numDOF = nodePtr->getNumberDOF();
    if (numDOF < spConstraint->getDOF_Number()) {
      opserr << "Domain::addSP_Constraint - cannot add as node with tag" <<
	nodeTag << "does not have associated constrained DOF\n"; 

	return false;
    }      
#endif

  // now add it to the pattern
  TaggedObject *thePattern = theLoadPatterns->getComponentPtr(pattern);
  if (thePattern == 0) {
      opserr << "Domain::addSP_Constraint - cannot add as pattern with tag" <<
	pattern << "does not exist in domain\n"; 
			      
      return false;
  }
  LoadPattern *theLoadPattern = (LoadPattern *)thePattern;
  bool result = theLoadPattern->addSP_Constraint(spConstraint);
  if (result == false) {
    opserr << "Domain::addSP_Constraint - " << pattern << "pattern could not add the SP_Constraint\n"; 
			      
    return false;
  }

  spConstraint->setDomain(this);
  this->domainChange();  

  return true;
}

bool 
Domain::addNodalLoad(NodalLoad *load, int pattern)
{
    int nodTag = load->getNodeTag();
    Node *res = this->getNode(nodTag);
    if (res == 0) {
      opserr << "Domain::addNodalLoad() - no node with tag " << nodTag << 
	" exists in the model, not adding the nodal load "  << *load << endln;
	return false;
    }

    // now add it to the pattern
    TaggedObject *thePattern = theLoadPatterns->getComponentPtr(pattern);
    if (thePattern == 0) {
      opserr << "Domain::addNodalLoad() - no pattern with tag " << 
	pattern << " in the model, not adding the nodal load "  << *load << endln;
      
	return false;
    }
    LoadPattern *theLoadPattern = (LoadPattern *)thePattern;
    bool result = theLoadPattern->addNodalLoad(load);
    if (result == false) {
      opserr << "Domain::addNodalLoad() - pattern with tag " << 
	pattern << " could not add the load " << *load << endln;
				
      return false;
    }

    load->setDomain(this);    // done in LoadPattern::addNodalLoad()
    //this->domainChange(); // a nodal load does not change the domain

    return result;
}    


bool 
Domain::addElementalLoad(ElementalLoad *load, int pattern)
{
    // now add it to the pattern
    TaggedObject *thePattern = theLoadPatterns->getComponentPtr(pattern);
    if (thePattern == 0) {
      opserr << "Domain::addElementalLoad() - no pattern with tag " << pattern << 
	"exits in  the model, not adding the ele load " << *load << endln;

	return false;
    }
    LoadPattern *theLoadPattern = (LoadPattern *)thePattern;
    bool result = theLoadPattern->addElementalLoad(load);
    if (result == false) {
      opserr << "Domain::addElementalLoad() - no pattern with tag" << 
	pattern << "in  the model, not adding the ele load" << *load << endln;
      return false;
    }


    // load->setDomain(this); // done in LoadPattern::addElementalLoad()
    this->domainChange();
    return result;
}


/* GENERAL NOTE ON REMOVAL OF COMPONENTS:
**   downward casts (while bad) are o.k. as only the type
**   of components can be added to the storage objects, e.g.
**   only elements can be added to theElements therefore
**   casting a DomainComponent from theElements to an Element is o.k.
*/

void
Domain::clearAll(void) {
  // clear the loads and constraints from any load pattern
  LoadPatternIter &thePatterns = this->getLoadPatterns();
  LoadPattern *thePattern;
  while ((thePattern = thePatterns()) != 0)
    thePattern->clearAll();

  // Ladruno WP-107 red-team S3: `wipe` must make the threaded-loop audit speak
  // again. Bumping the generation (rather than resetting the announce state to
  // NONE) also covers the case where the next model reaches the SAME outcome --
  // it is a different model and says so.
  ladrunoEleGeneration++;

  // Ladruno (relativeMassDamping): references die with the model (nodes hold
  // non-owning pointers and are deleted below).
  OPS_clearAllRelativeMassDampings();

  // clean out the containers
  theElements->clearAll();
  theNodes->clearAll();
  theSPs->clearAll();
  thePCs->clearAll();
  theMPs->clearAll();
  theEQs->clearAll();   // Ladruno (ADR-30): upstream clearAll() omitted EQ_Constraints
                        // (added later) -> `wipe` leaked them into the next model; any
                        // handler that reads getEQs() (LadrunoProjection) then mis-assembles.
  theLoadPatterns->clearAll();
  theParameters->clearAll();
  numParameters = 0;

  // Ladruno (ADR-69/ADR-72 P3): restart the energy-channel totals with the
  // model. Process-lifetime totals poisoned every later model in the process
  // after a diverged run (non-finite publications) and silently ABSORBED a
  // later model's small increments after a huge-but-finite one (total + dE ==
  // total in double precision). wipe() destroys every producer and consumer,
  // so this is the semantic zero point. See LadrunoEnergyChannels.h.
  Ladruno::EnergyChannelRegistry::instance().resetOnWipe();

  // remove the recorders
  int i;
  for (i=0; i<numRecorders; i++)
	  if (theRecorders[i] != 0)
    delete theRecorders[i];
  numRecorders = 0; 

  if (theRecorders != 0) {
    delete [] theRecorders;
    theRecorders = 0;
  }

  for (i=0; i<numRegions; i++)
    delete theRegions[i];
  numRegions = 0;

  if (theRegions != 0) {
    delete [] theRegions;
    theRegions = 0;
  }

  // Ladruno (ADR-39): wipe the contact engine too. Like the theEQs->clearAll()
  // fix above (ADR-30), an omitted cleanup here would leak the contact subsystem
  // into the next model after ops.wipe(). NOTE: this is Domain::clearAll (the wipe
  // path) — domainChanged runs AnalysisModel::clearAll, which does NOT reach here,
  // so the contact engine correctly survives a re-analysis.
  if (theContactDomain != 0) {
    delete theContactDomain;
    theContactDomain = 0;
  }

  // Ladruno (WP-101 r2): clear a held-load augmentation sweep that was never closed. While
  // contactAugmenting is ON this Domain commits recorder-silently, so leaking it across a
  // `wipe` into the next model would silently produce empty recorder files there.
  contactAugmenting = false;
  m_loadConstActive = false;   // Ladruno WP-209

  // set the time back to 0.0
  currentTime = 0.0;
  committedTime = 0.0;
  dT = 0.0;

  this->setModalDampingFactors(0);

  // Ladruno ADR46: a wiped model has no damping and no spectrum. The Rayleigh
  // copy is new at ADR46 (upstream had nothing to reset — factors lived only
  // on the destroyed elements); theEigenvalues surviving wipe() was a latent
  // upstream leak that ADR46's domain-coupled complexEigen turned observable
  // (stale spectrum from the PREVIOUS model answers for the new one, and
  // getEigenvalues() exit(-1)s when genuinely unset — see getNumEigenvalues).
  dmpAlphaM = 0.0;  dmpBetaK = 0.0;  dmpBetaK0 = 0.0;  dmpBetaKc = 0.0;
  if (theEigenvalues != 0) {
    delete theEigenvalues;
    theEigenvalues = 0;
  }
  theEigenvalueSetTime = 0.0;

  // set the bounds around the origin
  initBounds = true;
  theBounds(0) = 0;
  theBounds(1) = 0;
  theBounds(2) = 0;
  theBounds(3) = 0;
  theBounds(4) = 0;
  theBounds(5) = 0;
  
  currentGeoTag = 0;
  lastGeoSendTag = -1;
  
  // rest the flag to be as initial
  hasDomainChangedFlag = false;
  nodeGraphBuiltFlag = false;
  eleGraphBuiltFlag = false;
  
  dbEle =0; dbNod =0; dbSPs =0; dbPCs = 0; dbMPs = 0; dbEQs = 0; dbLPs = 0; dbParam = 0;
  dbContact = 0;   // Ladruno: ADR-78 P2

  currentGeoTag = 0;
  lastGeoSendTag = -1;
  lastChannel = 0;

  // rest the flag to be as initial
  hasDomainChangedFlag = false;
  nodeGraphBuiltFlag = false;
  eleGraphBuiltFlag = false;

  if (theNodeGraph != 0)
    delete theNodeGraph;
  theNodeGraph = 0;

  if (theElementGraph != 0)
    delete theElementGraph;
  theElementGraph = 0;
  
  dbEle =0; dbNod =0; dbSPs =0; dbPCs = 0; dbMPs = 0; dbEQs = 0; dbLPs = 0; dbParam = 0;
  dbContact = 0;   // Ladruno: ADR-78 P2
}


Element *
Domain::removeElement(int tag)
{
  // remove the object from the container    
  TaggedObject *mc = theElements->removeComponent(tag);
  
  // if not there return 0
  if (mc == 0) 
      return 0;

  // otherwise mark the domain as having changed
  this->domainChange();
  ladrunoEleGeneration++;   // Ladruno WP-107 red-team S3: re-announce the audit
  
  // perform a downward cast to an Element (safe as only Element added to
  // this container, 0 the Elements DomainPtr and return the result of the cast  
  Element *result = (Element *)mc;
  //  result->setDomain(0);
  return result;
}

Node *
Domain::removeNode(int tag)
{
  // remove the object from the container
  TaggedObject *mc = theNodes->removeComponent(tag);
  
  // if not there return 0
  if (mc == 0) 
      return 0;  

  // mark the domain has having changed 
  this->domainChange();

  // adjust node bounds 
  resetBounds = true;
  
  // perform a downward cast to a Node (safe as only Node added to
  // this container and return the result of the cast
  Node *result = (Node *)mc;
  // result->setDomain(0);
  

  return result;
}


int
Domain::removeSP_Constraint(int theNode, int theDOF, int loadPatternTag)
{
  SP_Constraint *theSP =0;
  bool found = false;
  int spTag = 0;

  if (loadPatternTag == -1) {
    SP_ConstraintIter &theSPs = this->getSPs();
    while ((found == false) && ((theSP = theSPs()) != 0)) {
      int nodeTag = theSP->getNodeTag();
      int dof = theSP->getDOF_Number();
      if (nodeTag == theNode && dof == theDOF) {
	spTag = theSP->getTag();
	found = true;
      }
    }
    
  } else {

    LoadPattern *thePattern = this->getLoadPattern(loadPatternTag);
    if (thePattern != 0) {
      SP_ConstraintIter &theSPs = thePattern->getSPs();
      while ((found == false) && ((theSP = theSPs()) != 0)) {
	int nodeTag = theSP->getNodeTag();
	int dof = theSP->getDOF_Number();
	if (nodeTag == theNode && dof == theDOF) {
	  spTag = theSP->getTag();
	  found = true;
	}
      }
    }
  }

  if (found == true)
    theSP = this->removeSP_Constraint(spTag);

  // mark the domain has having changed regardless if SP constrain was there or not
  this->domainChange();

  if (theSP != 0) {
    delete theSP;
    return 1;
  }
   
  return 0;
}

SP_Constraint *
Domain::removeSP_Constraint(int tag)
{
    // remove the object from the container    
    TaggedObject *mc = theSPs->removeComponent(tag);
    
    // if not there return 0    
    if (mc == 0) 
	return 0;

    // mark the domain as having changed    
    this->domainChange();
    
    // perform a downward cast, set the objects domain pointer to 0
    // and return the result of the cast    
    SP_Constraint *result = (SP_Constraint *)mc;
    // result->setDomain(0);

    // should check that theLoad and result are the same    
    return result;
}

Pressure_Constraint *
Domain::removePressure_Constraint(int tag)
{
    // remove the object from the container    
    TaggedObject *mc = thePCs->removeComponent(tag);
    
    // if not there return 0    
    if (mc == 0) 
	return 0;

    // mark the domain as having changed    
    this->domainChange();
    
    // perform a downward cast, set the objects domain pointer to 0
    // and return the result of the cast    
    Pressure_Constraint *result = (Pressure_Constraint *)mc;
    // result->setDomain(0);
    
    // should check that theLoad and result are the same    
    return result;
}

MP_Constraint *
Domain::removeMP_Constraint(int tag)
{
    // remove the object from the container        
    TaggedObject *mc = theMPs->removeComponent(tag);
    
    // if not there return 0    
    if (mc == 0) 
	return 0;

    // mark the domain as having changed    
    this->domainChange();
    
    // perform a downward cast, set the objects domain pointer to 0
    // and return the result of the cast        
    MP_Constraint *result = (MP_Constraint *)mc;
    // result->setDomain(0);
    return result;
}    


int
Domain::removeMP_Constraints(int nodeTag)
{
  ID tagsToRemove(0); int sizeTags = 0;
  MP_Constraint *theMP = 0;
  MP_ConstraintIter &theMPIter = this->getMPs();
  while ((theMP = theMPIter()) != 0) {
    int cNode = theMP->getNodeConstrained();
    if (cNode == nodeTag) {
      int mpTag = theMP->getTag();
      tagsToRemove[sizeTags] = mpTag;
      sizeTags++;
    }
  }

  if (sizeTags == 0)
    return 0;

  for (int i=0; i<sizeTags; i++) {
    int  tag = tagsToRemove(i);
    TaggedObject *mc = theMPs->removeComponent(tag);
    if (mc != 0)
      delete mc;
  }
    
  // mark the domain as having changed    
  this->domainChange();
    
  return sizeTags;
}    


EQ_Constraint *
Domain::removeEQ_Constraint(int tag)
{
    // remove the object from the container        
    TaggedObject *mc = theMPs->removeComponent(tag);
    
    // if not there return 0    
    if (mc == 0) 
	return 0;

    // mark the domain as having changed    
    this->domainChange();
    
    // perform a downward cast, set the objects domain pointer to 0
    // and return the result of the cast        
    EQ_Constraint *result = (EQ_Constraint *)mc;
    // result->setDomain(0);
    return result;
}    


int
Domain::removeEQ_Constraints(int nodeTag)
{
  ID tagsToRemove(0); int sizeTags = 0;
  EQ_Constraint *theEQ = 0;
  EQ_ConstraintIter &theEQIter = this->getEQs();
  while ((theEQ = theEQIter()) != 0) {
    int cNode = theEQ->getNodeConstrained();
    if (cNode == nodeTag) {
      int eqTag = theEQ->getTag();
      tagsToRemove[sizeTags] = eqTag;
      sizeTags++;
    }
  }

  if (sizeTags == 0)
    return 0;

  for (int i=0; i<sizeTags; i++) {
    int  tag = tagsToRemove(i);
    TaggedObject *mc = theEQs->removeComponent(tag);
    if (mc != 0)
      delete mc;
  }
    
  // mark the domain as having changed    
  this->domainChange();
    
  return sizeTags;
}    


Parameter *
Domain::removeParameter(int tag)
{
  Parameter *theParam = (Parameter*) theParameters->getComponentPtr(tag);

  if (theParam != 0) {

    // Find where RV is located
    int index;
    for (index = 0; index < numParameters; index++) {
      if (paramIndex[index] == tag)
	break;
    }

    // Shift indices down by one
    for (int i = index; i < numParameters-1; i++) {
      paramIndex[i] = paramIndex[i+1];
      Parameter *otherParam = this->getParameterFromIndex(i);
      otherParam->setGradIndex(i);
    }

    // Now remove the component
    theParameters->removeComponent(tag);

    numParameters--;
  }

  return 0;

  /*
  // remove the object from the container    
  TaggedObject *mc = theParameters->removeComponent(tag);
  
  // if not there return 0
  if (mc == 0) 
      return 0;

  // otherwise mark the domain as having changed
  this->domainChange();
  
  // perform a downward cast to an Element (safe as only Element added to
  // this container, 0 the Elements DomainPtr and return the result of the cast  
  Parameter *result = (Parameter *)mc;
  //  result->setDomain(0);
  return result;
  */
}

LoadPattern *
Domain::removeLoadPattern(int tag)
{
    // remove the object from the container            
    TaggedObject *obj = theLoadPatterns->removeComponent(tag);
    
    // if not there return 0    
    if (obj == 0)
	return 0;
    
    // perform a downward cast, set the objects domain pointer to 0
    // and return the result of the cast            
    LoadPattern *result = (LoadPattern *)obj;
    // result->setDomain(0);

    //
    // now set the Domain pointer for all loads and SP constraints 
    // in the loadPattern to be 0
    //
    
    NodalLoad *theNodalLoad;
    NodalLoadIter &theNodalLoads = result->getNodalLoads();
    while ((theNodalLoad = theNodalLoads()) != 0) {
      // theNodalLoad->setDomain(0);
    }

    ElementalLoad *theElementalLoad;
    ElementalLoadIter &theElementalLoads = result->getElementalLoads();
    while ((theElementalLoad = theElementalLoads()) != 0) {
      // theElementalLoad->setDomain(0);
    }

    int numSPs = 0;
    SP_Constraint *theSP_Constraint;
    SP_ConstraintIter &theSP_Constraints = result->getSPs();
    while ((theSP_Constraint = theSP_Constraints()) != 0) {
	numSPs++;
	// theSP_Constraint->setDomain(0);
    }

    // mark the domain has having changed if numSPs > 0
    // as the constraint handlers have to be redone
    if (numSPs > 0)
      this->domainChange();

    // finally return the load pattern
    return result;    
}    





NodalLoad *
Domain::removeNodalLoad(int tag, int loadPattern)
{
  // remove the object from the container            
  LoadPattern *theLoadPattern = this->getLoadPattern(loadPattern);
    
  // if not there return 0    
  if (theLoadPattern == 0)
    return 0;
    
  return theLoadPattern->removeNodalLoad(tag);
}    


ElementalLoad *
Domain::removeElementalLoad(int tag, int loadPattern)
{
  // remove the object from the container            
  LoadPattern *theLoadPattern = this->getLoadPattern(loadPattern);
    
  // if not there return 0    
  if (theLoadPattern == 0)
    return 0;
    
  return theLoadPattern->removeElementalLoad(tag);
}    


SP_Constraint *
Domain::removeSP_Constraint(int tag, int loadPattern)
{
  // remove the object from the container            
  LoadPattern *theLoadPattern = this->getLoadPattern(loadPattern);
    
  // if not there return 0    
  if (theLoadPattern == 0)
    return 0;
    
  SP_Constraint *theSP = theLoadPattern->removeSP_Constraint(tag);
  if (theSP != 0)
    this->domainChange();

  return theSP;
}    

ElementIter &
Domain::getElements()
{
    theEleIter->reset();    
    return *theEleIter;
}


NodeIter &
Domain::getNodes()
{
    theNodIter->reset();    
    return *theNodIter;
}

SP_ConstraintIter &
Domain::getSPs()
{
    theSP_Iter->reset();
    return *theSP_Iter;
}

Pressure_ConstraintIter &
Domain::getPCs()
{
    thePC_Iter->reset();
    return *thePC_Iter;
}

SP_ConstraintIter &
Domain::getDomainAndLoadPatternSPs()
{
    allSP_Iter->reset();
    return *allSP_Iter;
}


MP_ConstraintIter &
Domain::getMPs()
{
    theMP_Iter->reset();
    return *theMP_Iter;
}


EQ_ConstraintIter &
Domain::getEQs()
{
    theEQ_Iter->reset();
    return *theEQ_Iter;
}


LoadPatternIter &
Domain::getLoadPatterns()
{
    theLoadPatternIter->reset();
    return *theLoadPatternIter;
}

ParameterIter &
Domain::getParameters()
{
    theParamIter->reset();
    return *theParamIter;
}

/* GENERAL NOTE ON RETRIEVAL OF COMPONENT PTRs:
**   downward casts (while bad) are o.k. as only the type
**   of components can be added to the storage objects, e.g.
**   only elements can be added to theElements
*/

Element *
Domain::getElement(int tag) 
{
  TaggedObject *mc = theElements->getComponentPtr(tag);
  
  // if not there return 0 otherwise perform a cast and return that
  if (mc == 0) 
      return 0;
  Element *result = (Element *)mc;
  return result;
}


Node *
Domain::getNode(int tag) 
{
  TaggedObject *mc = theNodes->getComponentPtr(tag);

  // if not there return 0 otherwise perform a cast and return that  
  if (mc == 0) 
      return 0;  
  Node *result = (Node *)mc;
  return result;
}

SP_Constraint *
Domain::getSP_Constraint(int tag) 
{
  TaggedObject *mc = theSPs->getComponentPtr(tag);

  // if not there return 0 otherwise perform a cast and return that  
  if (mc == 0) 
      return 0;
  SP_Constraint *result = (SP_Constraint *)mc;
  return result;
}

Pressure_Constraint *
Domain::getPressure_Constraint(int tag) 
{
    TaggedObject *mc = thePCs->getComponentPtr(tag);

    // if not there return 0 otherwise perform a cast and return that  
    if (mc == 0) 
        return 0;
    Pressure_Constraint *result = (Pressure_Constraint *)mc;
    return result;
}

MP_Constraint *
Domain::getMP_Constraint(int tag) 
{
  TaggedObject *mc = theMPs->getComponentPtr(tag);

  // if not there return 0 otherwise perform a cast and return that
  if (mc == 0) 
      return 0;
  MP_Constraint *result = (MP_Constraint *)mc;
  return result;
}

EQ_Constraint *
Domain::getEQ_Constraint(int tag) 
{
  TaggedObject *mc = theEQs->getComponentPtr(tag);

  // if not there return 0 otherwise perform a cast and return that
  if (mc == 0) 
      return 0;
  EQ_Constraint *result = (EQ_Constraint *)mc;
  return result;
}

Parameter *
Domain::getParameter(int tag) 
{
  TaggedObject *mc = theParameters->getComponentPtr(tag);

  // if not there return 0 otherwise perform a cast and return that
  if (mc == 0) 
      return 0;
  Parameter *result = (Parameter *)mc;
  return result;
}

Parameter *
Domain::getParameterFromIndex(int index)
{
  if (index >= 0 && index < numParameters)
    return this->getParameter(paramIndex[index]);

  else {
    opserr << "Domain::getParameterFromIndex -- index " << index << " out of bounds 0 ... " << numParameters-1 << endln;
    return 0;
  }

}

int
Domain::getParameterIndex(int tag)
{
  int index;

  // Find index of RV with specified tag
  for (index = 0; index < numParameters; index++) {
    if (paramIndex[index] == tag)
      break;
  }

  if (index == numParameters) {
    opserr << "Domain::getParameterIndex -- parameter with tag " << tag << " not found" << endln;
    return -1;
  }

  return index;
}

LoadPattern *
Domain::getLoadPattern(int tag) 
{
  TaggedObject *mc = theLoadPatterns->getComponentPtr(tag);
  // if not there return 0 otherwise perform a cast and return that  
  if (mc == 0) 
      return 0;
  LoadPattern *result = (LoadPattern *)mc;
  return result;
}


double
Domain::getCurrentTime(void) const
{
    return currentTime;
}

double
Domain::getDT(void) const
{
    return dT;
}

int
Domain::getCommitTag(void) const
{
  return commitTag;
}


int 
Domain::getNumElements(void) const
{
    return theElements->getNumComponents();
}
int 
Domain::getNumNodes(void) const
{
    return theNodes->getNumComponents();
}

int 
Domain::getNumSPs(void) const
{
    return theSPs->getNumComponents();
}

int 
Domain::getNumPCs(void) const
{
    return thePCs->getNumComponents();
}

int 
Domain::getNumMPs(void) const
{
    return theMPs->getNumComponents();
}

int 
Domain::getNumEQs(void) const
{
    return theEQs->getNumComponents();
}

int 
Domain::getNumLoadPatterns(void) const
{
    return theLoadPatterns->getNumComponents();
}

int 
Domain::getNumParameters(void) const
{
  return theParameters->getNumComponents();
}

const Vector &
Domain::getPhysicalBounds(void)
{
    // reset bounds if nodes were deleted
    if (resetBounds) {
        initBounds = true;
        theBounds(0) = 0;
        theBounds(1) = 0;
        theBounds(2) = 0;
        theBounds(3) = 0;
        theBounds(4) = 0;
        theBounds(5) = 0;
        if (theNodes->getNumComponents() != 0) {
            initBounds = false;
            Node* nodePtr;
            NodeIter& theNodeIter = this->getNodes();
            // initialize with first node
            nodePtr = theNodeIter();
            const Vector& crds = nodePtr->getCrds();
            int dim = crds.Size();
            double x, y, z;
            if (dim >= 1) {
                x = crds(0);
                theBounds(0) = x;
                theBounds(3) = x;
            }
            if (dim >= 2) {
                y = crds(1);
                theBounds(1) = y;
                theBounds(4) = y;
            }
            if (dim == 3) {
                z = crds(2);
                theBounds(2) = z;
                theBounds(5) = z;
            }
            // adjust for other nodes
            while ((nodePtr = theNodeIter()) != 0) {
                const Vector& crds = nodePtr->getCrds();
                dim = crds.Size();
                if (dim >= 1) {
                    x = crds(0);
                    if (x < theBounds(0)) theBounds(0) = x;
                    if (x > theBounds(3)) theBounds(3) = x;
                }
                if (dim >= 2) {
                    y = crds(1);
                    if (y < theBounds(1)) theBounds(1) = y;
                    if (y > theBounds(4)) theBounds(4) = y;
                }
                if (dim == 3) {
                    z = crds(2);
                    if (z < theBounds(2)) theBounds(2) = z;
                    if (z > theBounds(5)) theBounds(5) = z;
                }
            }
        }
        resetBounds = false;
    }
    
    return theBounds;
}

const Vector *
Domain::getNodeResponse(int nodeTag, NodeResponseType responseType)
{
  Node *theNode = this->getNode(nodeTag);
  if (theNode == 0)
    return NULL;
  else 
    return theNode->getResponse(responseType);
}


static Vector responseData(0);

const Vector *
Domain::getElementResponse(int eleTag, const char **argv, int argc)
{
  Element *theEle = this->getElement(eleTag);
  if (theEle == 0)
    return NULL;
  else  {

    if (argc == 1) {
      if (strcmp(argv[0],"forces") == 0) {
	return &(theEle->getResistingForce());
      } else if (strcmp(argv[0],"nodeTags") == 0) {
	const ID&theNodes = theEle->getExternalNodes();
	int size = theNodes.Size();
	if (responseData.Size() != size) 
	  responseData.resize(size);
	for (int i=0; i<size; i++)
	  responseData(i) = theNodes(i);
	return &responseData;
      }
    }
	
    DummyStream dummy;
    Response *theResponse = theEle->setResponse(argv, argc, dummy);
    if (theResponse == 0) {
      return 0;	  
    }

    if (theResponse->getResponse() < 0) {
      delete theResponse;
      return 0;
    }

    Information &eleInfo = theResponse->getInformation();
    //const Vector *data = &(eleInfo.getData());
    responseData = eleInfo.getData();
    delete theResponse;
    return &responseData;
  }
}


Graph  &
Domain::getElementGraph(void)
{
    if (eleGraphBuiltFlag == false) {
	// if the current graph is out of date .. delete it so we can start again
	if (theElementGraph != 0) {
	    delete theElementGraph;
	    theElementGraph = 0;
	}	
	// create an empty graph 
        theElementGraph = new Graph(this->getNumElements()+START_VERTEX_NUM);

	if (theElementGraph == 0) {// if still 0 try a smaller one
	    theElementGraph = new Graph();
	    
	    if (theElementGraph == 0) { // if still 0 out of memory
		opserr << "Domain::getElementGraph() - out of memory\n";
		exit(-1);
	    }
	}

	// now build the graph
	if (this->buildEleGraph(theElementGraph) == 0)
	    eleGraphBuiltFlag = true;
	else
	    opserr << "Domain::getElementGraph() - failed to build the element graph\n";	    
    }
    
    // return the Graph
    return *theElementGraph;
}


Graph  &
Domain::getNodeGraph(void)
{
    if (nodeGraphBuiltFlag == false) {
	
	// if the current graph is out of date .. delete it so we can start again
	if (theNodeGraph != 0) {
	    delete theNodeGraph;
	    theNodeGraph = 0;
	}

	// try to get a graph as big as we should need
	theNodeGraph = new Graph(this->getNumNodes()+START_VERTEX_NUM);
	
	if (theNodeGraph == 0) { // if still 0 try a smaller one
	    theNodeGraph = new Graph();

	    if (theNodeGraph == 0) {// if still 0 out of memory
		opserr << "Domain::getNodeGraph() - out of memory\n";
		exit(-1);
	    }
	}

       // now build the graph
	if (this->buildNodeGraph(theNodeGraph) == 0)
	    nodeGraphBuiltFlag = true;
	else
	    opserr << "Domain::getNodeGraph() - failed to build the node graph\n";
    }

    // return the Graph
    return *theNodeGraph;
}

void
Domain::clearElementGraph(void) {
  if (theElementGraph != 0)
    delete theElementGraph;
  theElementGraph = 0;

  eleGraphBuiltFlag = false;
}

void
Domain::clearNodeGraph(void) {
  if (theNodeGraph != 0)
    delete theNodeGraph;
  theNodeGraph = 0;

  nodeGraphBuiltFlag = false;
}



void
Domain::setCommitTag(int newTag)
{
    commitTag = newTag;
}

void
Domain::setCurrentTime(double newTime)
{
    currentTime = newTime;
    dT = currentTime - committedTime;
}

void
Domain::setCommittedTime(double newTime)
{
    committedTime = newTime;
    dT = currentTime - committedTime;
}

void
Domain::setCreep(int newCreep)
{
  ops_Creep = newCreep;
}

int
Domain::getCreep(void) const
{
  return ops_Creep;
}

void
Domain::applyLoad(double timeStep)
{

    // set the current pseudo time in the domai to be newTime
    currentTime = timeStep;
    dT = currentTime - committedTime;

    //
    // first loop over nodes and elements getting them to first zero their loads
    //

    Node *nodePtr;
    NodeIter &theNodeIter = this->getNodes();
    while ((nodePtr = theNodeIter()) != 0)
	nodePtr->zeroUnbalancedLoad();

    Element *elePtr;
    ElementIter &theElemIter = this->getElements();    
    while ((elePtr = theElemIter()) != 0)
	if (elePtr->isSubdomain() == false)
	    elePtr->zeroLoad();    

    // now loop over load patterns, invoking applyLoad on them
    LoadPattern *thePattern;
    LoadPatternIter &thePatterns = this->getLoadPatterns();
    while((thePattern = thePatterns()) != 0)
      thePattern->applyLoad(timeStep);

    //
    // finally loop over the MP_Constraints and SP_Constraints of the domain
    //

    MP_ConstraintIter &theMPs = this->getMPs();
    MP_Constraint *theMP;
    while ((theMP = theMPs()) != 0)
      theMP->applyConstraint(timeStep);
    
    EQ_ConstraintIter &theEQs = this->getEQs();
    EQ_Constraint *theEQ;
    while ((theEQ = theEQs()) != 0)
      theEQ->applyConstraint(timeStep);
    
    SP_ConstraintIter &theSPs = this->getSPs();
    SP_Constraint *theSP;
    while ((theSP = theSPs()) != 0) {
      theSP->applyConstraint(timeStep);
    }

    ops_Dt = dT;
}


void
Domain::setLoadConstant(void)
{
    m_loadConstActive = true;   // Ladruno WP-209
    // loop over all the load patterns that are currently added to the domain
    // getting them to set their loads as now constant
    LoadPattern *thePattern;
    LoadPatternIter &thePatterns = this->getLoadPatterns();
    while((thePattern = thePatterns()) != 0)
      thePattern->setLoadConstant();
}


void
Domain::unsetLoadConstant(void)
{
    m_loadConstActive = false;   // Ladruno WP-209
    // loop over all the load patterns that are currently added to the domain
    // getting them to set their loads as now constant
    LoadPattern *thePattern;
    LoadPatternIter &thePatterns = this->getLoadPatterns();
    while((thePattern = thePatterns()) != 0)
      thePattern->unsetLoadConstant();
}


int
Domain::initialize(void)
{
  Element *elePtr;
  ElementIter &theElemIter = this->getElements();    
  while ((elePtr = theElemIter()) != 0) 
    // lvalue needed here for M$ VC++ compiler -- MHS
	// and either the  VS2011 or intel compiler does not like it!
#ifndef _VS2011
    Matrix initM(elePtr->getInitialStiff());

#else
	 elePtr->getInitialStiff();
#endif


  return 0;
}


int
Domain::setRayleighDampingFactors(double alphaM, double betaK, double betaK0, double betaKc)
{
  // Ladruno ADR46: keep a domain-level copy (the element/node cascade below
  // discards the factors; complex-modal projection reads them back)
  dmpAlphaM = alphaM;  dmpBetaK = betaK;  dmpBetaK0 = betaK0;  dmpBetaKc = betaKc;

  int result = 0;
  Element *elePtr;
  ElementIter &theElemIter = this->getElements();
  while ((elePtr = theElemIter()) != 0)
    result += elePtr->setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);

  Node *nodePtr;
  NodeIter &theNodeIter = this->getNodes();
  while ((nodePtr = theNodeIter()) != 0) {
    result += nodePtr->setRayleighDampingFactor(alphaM);
  }

  return result;
}

// Ladruno ADR46
void
Domain::getRayleighDampingFactors(double &alphaM, double &betaK,
				  double &betaK0, double &betaKc) const
{
  alphaM = dmpAlphaM;  betaK = dmpBetaK;  betaK0 = dmpBetaK0;  betaKc = dmpBetaKc;
}

// Ladruno ADR46: non-exiting presence probe — getEigenvalues() exit(-1)s when
// the spectrum was never set, so callers that want to fail gracefully (the
// complexEigen command) must be able to ask first.
int
Domain::getNumEigenvalues(void) const
{
  return (theEigenvalues == 0) ? 0 : theEigenvalues->Size();
}


// Ladruno WP-196: a persistent scope name per recorder (the profiler keys its
// tree on the name pointer's string, so the names must outlive the run).
static const char *
ladrunoRecorderScopeName(int classTag, int i)
{
  static const char *lad[8] = {"rec.ladruno.0", "rec.ladruno.1", "rec.ladruno.2",
    "rec.ladruno.3", "rec.ladruno.4", "rec.ladruno.5", "rec.ladruno.6", "rec.ladruno.7"};
  static const char *oth[8] = {"rec.other.0", "rec.other.1", "rec.other.2",
    "rec.other.3", "rec.other.4", "rec.other.5", "rec.other.6", "rec.other.7"};
  if (classTag == RECORDER_TAGS_EnergyBalanceRecorder)
    return "rec.energyBalance";
  if (classTag == RECORDER_TAGS_NodeRecorder)
    return "rec.node";
  const int k = (i < 7) ? i : 7;
  return (classTag == RECORDER_TAGS_LadrunoRecorder) ? lad[k] : oth[k];
}

int
Domain::record(bool fromAnalysis)
{
  int res = 0;

  // invoke record on all recorders
  for (int i=0; i<numRecorders; i++)
    if (theRecorders[i] != 0)
      res += theRecorders[i]->record(commitTag, currentTime);
  
  // update the commitTag
  commitTag++;

  return res;
}

int
Domain::commit(void)
{
    // 
    // first invoke commit on all nodes and elements in the domain
    //
    // Ladruno WP-196: the commit phase split into nodes / elements / recorders
    // (coarse scopes, one branch each when the profiler is off).
    { OPS_PROFILE_SCOPE("commit.nodes");
    Node *nodePtr;
    NodeIter &theNodeIter = this->getNodes();
    while ((nodePtr = theNodeIter()) != 0) {
      nodePtr->commitState();
    }
    }

    // Ladruno WP-192: threaded element commit (per-type opt-in); false = serial.
    { OPS_PROFILE_SCOPE("commit.elements");
    if (this->ladrunoThreadedCommit() == false) {
      Element *elePtr;
      ElementIter &theElemIter = this->getElements();
      while ((elePtr = theElemIter()) != 0) {
        elePtr->commitState();
      }
    }
    }

    // Ladruno (WP-99 F7): a material that could NOT integrate this commit.
    //
    // The loop above drops every element's commitState() return -- that is
    // upstream's contract and WP-99 does not change it (ADR-33/34: a negative
    // "best-state" code from ASDConcrete3D and friends must NOT fail a step,
    // and at commit there is no sentinel-filtering element in the path to tell
    // the two apart). So a DECLARED refusal arrives out of band instead: a
    // material calls ladrunoNoteCommitRefusal() from its own commitState() and
    // this checks the count. Element-independent by construction, which is the
    // whole point -- before this, a discarding element (Brick, BbarBrick,
    // SSPquad, ...) swallowed the refusal and the run walked on; even on a
    // FORWARDING element only the NEXT step failed, so a driver ignoring the
    // return code kept going. Measured on the TIMs plane-strain strip: 25.9 M
    // capped commits, a straight-line load-settlement curve to 2674 kPa, every
    // step reported converged.
    //
    // Returning early here deliberately skips committedTime/dT and the recorder
    // loop: this commit is invalid, so it must leave no trace in the output
    // stream. Same shape as the ADR-73 overlay abort a few lines below.
    // AnalysisModel::commitDomain() turns a negative return into -2, which
    // StaticAnalysis / DirectIntegrationAnalysis / VariableTimeStep... all turn
    // into a failed step. Inert when no material ever declares a refusal (one
    // integer compare per commit), so stock decks are byte-identical.
    if (ladrunoPendingCommitRefusals() > 0) {                        // Ladruno WP-99 (F7)
      const int nRefused = ladrunoPendingCommitRefusals();
      ladrunoClearCommitRefusals();
      opserr << "Domain::commit() - " << nRefused
             << " integration point(s) REFUSED this commit (the material could not"
                " integrate the step it was asked to commit). Nodes and the"
                " sibling integration points have already committed, so the model"
                " state at this commit is INCONSISTENT: this commit is invalid and"
                " the analysis is being aborted. See the material's own warning"
                " above for the tag and the cause; under -implex the recoverable"
                " alternative is -implexControl, which refuses at the trial."
             << endln;
      return -1;
    }

    // Ladruno (ADR-39): commit contact pair state (gap0, friction) at the single
    // integrator-agnostic choke point (the design gate's BLOCKER-1 fix — the
    // ConstraintHandler is never called at commit).
    // Ladruno (ADR-155): pass the held-load augmentation flag so a `-augment request` mortar
    // contact augments only inside the ladrunoBeginAugment bracket (default contacts ignore it).
    // Ladruno: dT is the committed step, the soft-penalty step size of an integrator that forms
    // the residual at the committed time (stock CentralDifference).
    if (theContactDomain != 0)
      theContactDomain->commit(contactAugmenting, dT);

    // Ladruno (ADR-60): finite-sliding NTS re-emit. If a slave has migrated past the broad-phase
    // search band since the last sort, raise the domain-changed flag so the NEXT step re-handles
    // and re-emits the candidate set from the committed config (the silent pass-through fix). Gated
    // OFF the held-load augmentation sweep (no real motion there; a re-handle mid-Uzawa would
    // corrupt augmentation, gate GA-1) and inert unless a contact opted into -reemit (theReemit
    // empty ⇒ needsResort()==false ⇒ byte-identical to stock + the ADR-39 path).
    if (theContactDomain != 0 && !contactAugmenting && theContactDomain->needsResort(this))
      this->domainChange();

    // Ladruno (ADR-73): drive each LadrunoPorousOverlay pattern's staggered fluid
    // advance at this same integrator-agnostic choke point. Placed AFTER the
    // node/element commitState loops (committed displacements are final, so
    // Delta-u = u^{n+1} - u^n is exact) and BEFORE the dT = 0.0 reset below (the
    // fluid backward-Euler step still needs the timestep). A negative return code
    // is a hard fluid-solve failure -> abort the commit with that code. Inert
    // unless a 33022 pattern is present (a cheap scan of the load-pattern list;
    // no overlay => byte-identical to stock).
    {
      LoadPatternIter &theOverlayPatterns = this->getLoadPatterns();
      LoadPattern *theOverlayPattern;
      while ((theOverlayPattern = theOverlayPatterns()) != 0) {
        if (theOverlayPattern->getClassTag() == PATTERN_TAG_LadrunoPorousOverlay) {
          int overlayRes =
            ((LadrunoPorousOverlay *)theOverlayPattern)->onDomainCommit(currentTime, dT);
          if (overlayRes < 0) {
            opserr << "Domain::commit() - LadrunoPorousOverlay (tag "
                   << theOverlayPattern->getTag()
                   << ") onDomainCommit() FAILED, returned " << overlayRes << endln;
            return overlayRes;
          }
        }
      }
    }

    // set the new committed time in the domain
    committedTime = currentTime;
    dT = 0.0;

    // Ladruno (ADR-41 D1): a held-load within-step augmentation sweep (analyze_augmented at a
    // zero load increment) re-commits this Domain once per Uzawa pass to let theContactDomain
    // augment lambda — but those passes must NOT corrupt the recorder stream. When the flag is
    // ON, skip the recorder loop + commitTag bump so the augmentation produces NO spurious
    // recorder samples and advances NO commitTag (committedTime is already a no-op here — a
    // zero-increment LoadControl holds currentTime constant). The contact lambda update above
    // STILL runs (that is the point of the pass). Default OFF => byte-identical to stock.
    if (!contactAugmenting) {
      // invoke record on all recorders
      // Ladruno WP-196: one coarse scope per recorder (by class and position).
      OPS_PROFILE_SCOPE("commit.record");
      for (int i=0; i<numRecorders; i++)
        if (theRecorders[i] != 0) {
	  OPS_PROFILE_SCOPE(ladrunoRecorderScopeName(theRecorders[i]->getClassTag(), i));
	  theRecorders[i]->record(commitTag, currentTime);
        }

      // update the commitTag
      commitTag++;
    }
    return 0;
}

int
Domain::revertToLastCommit(void)
{
    // 
    // first invoke revertToLastCommit  on all nodes and elements in the domain
    //
    
    Node *nodePtr;
    NodeIter &theNodeIter = this->getNodes();
    while ((nodePtr = theNodeIter()) != 0)
	nodePtr->revertToLastCommit();
    
    Element *elePtr;
    ElementIter &theElemIter = this->getElements();
    while ((elePtr = theElemIter()) != 0) {
	elePtr->revertToLastCommit();
    }

    // Ladruno (ADR-39): revert contact pair state too (design gate BLOCKER-2 —
    // a failed implicit step calls revertToLastCommit; without this the rejected-
    // trial friction state would leak into the retry).
    if (theContactDomain != 0)
      theContactDomain->revertToLastCommit();

    // set the current time and load factor in the domain to last committed
    currentTime = committedTime;
    dT = 0.0;

    // apply load for the last committed time
    this->applyLoad(currentTime);

    return this->update();
}

int
Domain::revertToStart(void)
{
    m_loadConstActive = false;   // Ladruno WP-209
    // 
    // first invoke revertToLastCommit  on all nodes and 
    // elements in the domain
    //

    Node *nodePtr;
    NodeIter &theNodeIter = this->getNodes();
    while ((nodePtr = theNodeIter()) != 0) 
	nodePtr->revertToStart();

    Element *elePtr;
    ElementIter &theElements = this->getElements();
    while ((elePtr = theElements()) != 0) {
	elePtr->revertToStart();
    }

    // Ladruno (ADR-39, contact-review P2): reset the contact engine's path state too —
    // committed friction slip + engagement origins, ALM multipliers, edge-edge signs,
    // re-emit anchors/fingerprints/trigger — so revertToStart (ops.reset) returns contact
    // to the pristine t=0 state the way nodes/elements rewind. Without this a re-run
    // after reset silently started from the PREVIOUS run's friction/pressure history.
    if (theContactDomain != 0)
      theContactDomain->revertToStart();

    // ADDED BY TERJE //////////////////////////////////
    // invoke 'restart' on all recorders
    for (int i=0; i<numRecorders; i++) 
      if (theRecorders[i] != 0)
	theRecorders[i]->restart();
    /////////////////////////////////////////////////////

    // set the current time and load factor in the domain to last committed
    committedTime = 0;
    currentTime = 0;
    dT = 0.0;
    // apply load for the last committed time
    this->applyLoad(currentTime);

    return this->update();
}

int
Domain::update(void)
{
  // set the global constants
  ops_Dt = dT;
  ops_TheActiveDomain = this;

  int ok = 0;

  // Ladruno (40b finding 1): deep per-element-type update timing. The dominant
  // frame-lane cost (force-based interior iteration, IMK hinge Newton) runs in
  // element->update() and was invisible to the elem.tangent/elem.residual
  // buckets. Both scopes are inert unless the profiler deep gate is on.
  OPS_PROFILE_SCOPE_DEEP_NAMED(_ops_elemUpd, "elem.update");

  // Ladruno WP-107 (ADR-75b stage L3-1, desktop-scoped): the threaded element
  // state-determination loop. Returns false (and says why, once) whenever any
  // precondition is unmet, in which case the serial loop below runs unchanged.
  if (this->ladrunoThreadedUpdate(ok))
    return ok;

  // invoke update on all the ele's
  ElementIter &theEles = this->getElements();
  Element *theEle;

  while ((theEle = theEles()) != 0) {
    ops_TheActiveElement = theEle;
    {
      OPS_PROFILE_ELEMPTR_SCOPE(_ops_elemUpd, theEle);   // Ladruno (40b)
      ladrunoKeepWorstCode(ok, theEle->update());        // Ladruno (apeGmsh #2619): never `ok +=`
    }
  }

  if (ok != 0)
    opserr << "Domain::update - domain failed in update\n";

  return ok;
}


// ---------------------------------------------------------------------------
// Ladruno WP-107 red-team S3 -- the announcement gate.
//
// The audit in ladrunoThreadedUpdate() has ALWAYS re-run on every
// Domain::update(), so `wipe` + rebuild, a runtime `element`, and
// `remove element` were all handled CORRECTLY from the start. What was broken
// was only the message: three process-wide `static bool` latches meant the
// first model in a process printed and every later one was mute, including the
// refusals. A run that was quietly serial and a run that was threaded then look
// identical in a bench table -- the exact confusion the announcement exists to
// prevent -- and pytest, apeGmsh and any in-process parameter study live
// entirely in that blind spot (the perf sweep driver forks per run, which is
// the only reason the shipped bench was safe).
//
// The gate is therefore keyed on (element generation, outcome, tag, threads):
//   * a changed element set re-audits and re-announces (generation),
//   * a different refusing element is named (tag),
//   * a changed thread count is reported (threads),
//   * a steady state stays quiet, so a Newton iteration prints nothing.
// Returns true when the caller should print.
// ---------------------------------------------------------------------------
bool
Domain::ladrunoAnnounceAudit(int outcome, int tag, int nThreads)
{
  if (ladrunoAnnouncedGeneration == ladrunoEleGeneration &&
      ladrunoAnnouncedOutcome    == outcome &&
      ladrunoAnnouncedTag        == tag &&
      ladrunoAnnouncedThreads    == nThreads)
    return false;

  ladrunoAnnouncedGeneration = ladrunoEleGeneration;
  ladrunoAnnouncedOutcome    = outcome;
  ladrunoAnnouncedTag        = tag;
  ladrunoAnnouncedThreads    = nThreads;
  return true;
}


// ---------------------------------------------------------------------------
// Ladruno WP-107 (ADR-75b stage L3-1) -- the threaded "loop A".
//
// WHY THIS LOOP AND NO OTHER. ADR-75b section 2.1: Domain::update() contains no
// reduction into the SOE -- no addA, no addB, no shared accumulator. For an
// element whose update() touches only its own state and its own materials, the
// threaded loop performs the IDENTICAL arithmetic in the IDENTICAL order, so it
// is bit-identical to serial at every thread count and the fork's existing
// byte-identical oracles gate it unchanged. The two reducing loops (formTangent
// / formUnbalance) are NOT threaded here -- see the ADR note for why
// (FE_Element::theTangent is a class-wide pool: a 100% collision no element
// allowlist can mitigate).
//
// The five hazards ADR-75b section 5.4 says a grep-level audit cannot see, and
// what is done about each:
//   H2 element kernel statics -> per-class opt-in, default false
//                                (Element::ladrunoThreadSafeUpdate).
//   H3 shared mutable cursor  -> the iterator is snapshotted into a vector
//                                first; a naive shared-cursor pull SKIPS AND
//                                DUPLICATES elements.
//   H4 Node trial-state GETTERS lazily heap-allocate -> a serial pre-pass
//                                forces createDisp/createVel/createAccel before
//                                any thread runs.
//   H6 the deep profiler's per-element buckets are an unsynchronized shared
//      std::map write -> REFUSE to thread while the deep gate is armed.
//   H7 ops_TheActiveElement    -> thread_local (SRC/element/Element.cpp).
//
// Returns true when it ran the loop (ok is then the result); false means the
// caller must run the serial loop.
// ---------------------------------------------------------------------------
bool
Domain::ladrunoThreadedUpdate(int &ok)
{
#ifndef _LADRUNO_OPENMP
  (void)ok;
  return false;   // compiled out entirely
#else
  const int nThreads = ladruno_getNumThreads();
  if (nThreads <= 1)
    return false;   // the default: serial, byte-identical, no parallel region
  if (!ladruno_loopEnabled(LADRUNO_LOOP_UPDATE))
    return false;   // WP-192 diagnostic mask (LADRUNO_THREADS_LOOPS)

  // --- refusals. Announced once per DOMAIN per audit outcome, NOT once per
  // process (red-team S3): see Domain::ladrunoAnnounceAudit.

  // --- red-team B2: the MPI fence, FIRST because it is the widest.
  //
  // OpenSeesMP / OpenSeesPyMP (`_PARALLEL_INTERPRETERS`) give every rank a
  // PLAIN Domain -- SRC/tcl/commands.cpp:605 and
  // SRC/interpreter/OpenSeesCommands.cpp:221 -- so the PartitionedDomain /
  // Subdomain overrides below NEVER fire there, and the check underneath them
  // would happily thread every rank. Since the count is seeded from an
  // environment variable and mpiexec propagates the environment, a single
  // `set LADRUNO_THREADS=8` in a job script would silently make an np-8 run
  // 64-way oversubscribed.
  //
  // Ladruno WP-192: the refusal stays the DEFAULT, but an explicit
  // acknowledgement lifts it -- `ladrunoThreads <n> -hybrid` in the deck or
  // LADRUNO_THREADS_HYBRID=1 -- for the layouts with few ranks per node
  // (16x1, 2x8) where each rank carries more elements. An inherited
  // LADRUNO_THREADS alone still cannot oversubscribe a job.
  //
  // ladruno_parallelBuild() lives in its own per-target translation unit
  // because an #ifdef _PARALLEL_* written HERE would compile to nothing in
  // every binary: OPS_Domain is one OBJECT library built once with neither
  // define. See SRC/utility/LadrunoParallelBuild.cpp (and ADR-78 P1, which
  // measured that trap the hard way).
  if (ladruno_parallelBuild() && !ladruno_hybridAllowed()) {
    if (this->ladrunoAnnounceAudit(LADRUNO_TA_PARALLEL_BUILD, 0, nThreads))
      opserr << "WARNING ladrunoThreads: this is an MPI binary (OpenSeesSP / "
             << "OpenSeesMP / OpenSeesPyMP, " << ladruno_parallelRanks()
             << " rank(s)) -- the threaded element loops are REFUSED, running "
             << "SERIAL. LADRUNO_THREADS is inherited by every rank under "
             << "mpiexec, so honouring it alone would oversubscribe the job "
             << "silently. To run hybrid MPI+threads on purpose, add "
             << "`ladrunoThreads <n> -hybrid` to the deck or set "
             << "LADRUNO_THREADS_HYBRID=1 (WP-192), and size ranks x threads "
             << "to the cores.\n";
    return false;
  }

  if (this->ladrunoThreadedUpdateAllowed() == false) {
    if (this->ladrunoAnnounceAudit(LADRUNO_TA_PARTITIONED, 0, nThreads))
      opserr << "WARNING ladrunoThreads: the threaded element loop is NOT "
             << "available on a PartitionedDomain/Subdomain -- running SERIAL. "
             << "(OpenSeesMP's plain per-rank Domain is the hybrid path, "
             << "WP-192.)\n";
    return false;
  }

  // H6: the named deep scope is built by ONE thread outside the loop and every
  // ~ElemScope does a lazy std::map insert + counter RMW on that thread's node.
  // Concurrent std::map insertion is UB, and Profiler.h states the precondition
  // being violated. Refuse rather than race. (Coarse `-perStep` profiling is
  // unaffected: it times the scope, not per-element buckets.)
  if (ops_profiler::theProfiler().deep()) {
    if (this->ladrunoAnnounceAudit(LADRUNO_TA_PROFILER, 0, nThreads))
      opserr << "WARNING ladrunoThreads: the DEEP profiler gate is armed, whose "
             << "per-element buckets are not thread-safe -- running the element "
             << "loops SERIAL. Use coarse `profiler start -perStep` to time a "
             << "threaded run.\n";
    return false;
  }

  // --- H3: snapshot the shared mutable cursor into an index-addressable vector
  std::vector<Element *> eles;
  eles.reserve(theElements->getNumComponents());
  {
    ElementIter &theEles = this->getElements();
    Element *e;
    while ((e = theEles()) != 0)
      eles.push_back(e);
  }
  const int nEle = (int)eles.size();
  if (nEle < 2)
    return false;

  // --- the allowlist, PER ELEMENT (WP-192; WP-107 was all-or-nothing).
  //
  // Element's base implementation answers false, so an un-audited element is
  // never run concurrently with anything. WP-107 made the whole loop serial
  // when it met one; WP-192 keeps it in its SERIAL PLACE instead: the loop is
  // cut into maximal runs of consecutive audited elements, each run is
  // threaded, and every un-audited element runs alone, on the calling thread,
  // after the run before it has finished and before the run after it starts.
  // An un-audited element therefore sees exactly the state it sees serially
  // (the ADR-75b 2.1b "it may write shared node state" hazard stays fenced),
  // and only audited elements -- whose update() touches nothing but their own
  // state -- are reordered among themselves.
  std::vector<char> safe(nEle, 0);
  int nSafe = 0;
  int firstUnsafe = -1;
  for (int i = 0; i < nEle; i++) {
    if (eles[i]->ladrunoThreadSafeUpdate()) {
      safe[i] = 1;
      nSafe++;
    } else if (firstUnsafe < 0)
      firstUnsafe = i;
  }

  if (nSafe < 2) {
    if (firstUnsafe >= 0 &&
        this->ladrunoAnnounceAudit(LADRUNO_TA_ELEMENT, eles[firstUnsafe]->getTag(), nThreads))
      opserr << "WARNING ladrunoThreads: element " << eles[firstUnsafe]->getTag()
             << " (classTag " << eles[firstUnsafe]->getClassTag() << ") is not on the "
             << "thread-safe allowlist and fewer than 2 elements are -- running the "
             << "element loop SERIAL. See Ladruno_implementation/"
             << "192_ladruno_threaded_element_loops_adr.md for what qualifies.\n";
    return false;
  }

  // --- H4: force the lazy Node trial-state allocation NOW, on one thread.
  // getTrialDisp/getTrialVel/getTrialAccel call createDisp/createVel/
  // createAccel on first touch; two elements sharing a fresh node would both
  // allocate (leak + last-writer-wins + a live const Vector& into a freed
  // buffer). These three getters cover all three create* functions.
  {
    NodeIter &theNodeIter = this->getNodes();
    Node *nodePtr;
    while ((nodePtr = theNodeIter()) != 0) {
      nodePtr->getTrialDisp();
      nodePtr->getTrialVel();
      nodePtr->getTrialAccel();
    }
  }

  // Announce the outcome (fail-loud in BOTH directions: a quietly serial run and
  // a threaded one must not look alike in a bench table). Per DOMAIN per outcome
  // (red-team S3).
  if (nSafe == nEle) {
    if (this->ladrunoAnnounceAudit(LADRUNO_TA_THREADED, 0, nThreads))
      opserr << "ladrunoThreads: element update loop THREADED on " << nThreads
             << " threads (" << nEle << " elements)\n";
  } else {
    if (this->ladrunoAnnounceAudit(LADRUNO_TA_MIXED, eles[firstUnsafe]->getTag(), nThreads))
      opserr << "ladrunoThreads: element update loop PARTLY threaded on " << nThreads
             << " threads: " << nSafe << " of " << nEle << " elements threaded, "
             << (nEle - nSafe) << " run SERIAL in their place; the first of those, element "
             << eles[firstUnsafe]->getTag() << " (classTag "
             << eles[firstUnsafe]->getClassTag() << "), is not on the thread-safe "
             << "allowlist (WP-192 per-type opt-in).\n";
  }

  // --- the loop: threaded runs and serial singletons, in serial order.
  struct Ctx { Element **e; int *code; };
  struct Body {
    static int run(int i, void *c) {
      Ctx *ctx = (Ctx *)c;
      Element *e = ctx->e[i];
      ops_TheActiveElement = e;          // thread_local (WP-107, Element.cpp)
      const int r = e->update();
      ctx->code[i] = r;                  // apeGmsh #2619: kept per element, folded serially below
      return r;
    }
  };

  // apeGmsh #2619: the element codes are folded with ladrunoKeepWorstCode (the
  // most negative one wins), never summed. ladruno_parallelFor returns the
  // integer SUM of the body results, which is the wrapping reduction this
  // slice removes, so that return is ignored and each run's codes are reduced
  // from the per-element slots the bodies filled. `ff` still comes from the
  // bodies' nonzero returns.
  std::vector<int> codes(nEle, 0);
  int worst = 0;
  int firstFailIdx = nEle;
  int i = 0;
  while (i < nEle) {
    if (!safe[i]) {
      ops_TheActiveElement = eles[i];
      const int r = eles[i]->update();
      ladrunoKeepWorstCode(worst, r);
      if (r != 0 && i < firstFailIdx)
        firstFailIdx = i;
      i++;
      continue;
    }
    int j = i;
    while (j < nEle && safe[j])
      j++;
    Ctx ctx = { &eles[i], &codes[i] };
    int ff = j - i;
    (void)ladruno_parallelFor(j - i, nThreads, 8, &Body::run, &ctx, &ff);
    for (int k = i; k < j; k++)
      ladrunoKeepWorstCode(worst, codes[k]);
    if (ff < j - i && i + ff < firstFailIdx)
      firstFailIdx = i + ff;
    i = j;
  }

  // The serial loop leaves ops_TheActiveElement on the LAST element in
  // iteration order, and code after the loop can read it (ADR-75b H7). Restore
  // exactly that residual, so a threaded update leaves the same global state.
  ops_TheActiveElement = eles[nEle - 1];

  ladrunoKeepWorstCode(ok, worst);

  if (ok != 0) {
    opserr << "Domain::update - domain failed in update\n";
    if (firstFailIdx < nEle)
      opserr << "Domain::update - first failing element (serial order) is tag "
             << eles[firstFailIdx]->getTag() << endln;
  }

  return true;
#endif
}


// ---------------------------------------------------------------------------
// Ladruno WP-192 -- the threaded element COMMIT loop of Domain::commit().
//
// Same shape as the update loop above: no reduction (each element commits its
// own state); maximal runs of consecutive elements whose ladrunoThreadSafeCommit()
// is true are threaded, everything else commits alone in its serial place.
// Return values are dropped exactly as the serial loop drops them (upstream
// contract; WP-99 F7 reaches refusals out of band through
// ladrunoNoteCommitRefusal, whose counter WP-224 made atomic). The refusals and the
// announcement belong to the update loop, which always runs first.
// Returns true when it ran the loop.
// ---------------------------------------------------------------------------
bool
Domain::ladrunoThreadedCommit(void)
{
#ifndef _LADRUNO_OPENMP
  return false;
#else
  const int nThreads = ladruno_getNumThreads();
  if (nThreads <= 1)
    return false;
  if (ladruno_parallelBuild() && !ladruno_hybridAllowed())
    return false;
  if (!ladruno_loopEnabled(LADRUNO_LOOP_COMMIT))
    return false;   // WP-192 diagnostic mask
  if (this->ladrunoThreadedUpdateAllowed() == false)
    return false;
  if (ops_profiler::theProfiler().deep())
    return false;

  std::vector<Element *> eles;
  eles.reserve(theElements->getNumComponents());
  {
    ElementIter &theEles = this->getElements();
    Element *e;
    while ((e = theEles()) != 0)
      eles.push_back(e);
  }
  const int nEle = (int)eles.size();
  std::vector<char> safe(nEle, 0);
  int nSafe = 0;
  for (int i = 0; i < nEle; i++)
    if (eles[i]->ladrunoThreadSafeCommit()) {
      safe[i] = 1;
      nSafe++;
    }
  if (nSafe < 2)
    return false;

  struct Ctx { Element **e; };
  struct Body {
    static int run(int i, void *c) {
      ((Ctx *)c)->e[i]->commitState();
      return 0;
    }
  };

  Element *activeBefore = ops_TheActiveElement;
  int i = 0;
  while (i < nEle) {
    if (!safe[i]) {
      eles[i]->commitState();
      i++;
      continue;
    }
    int j = i;
    while (j < nEle && safe[j])
      j++;
    Ctx ctx = { &eles[i] };
    ladruno_parallelFor(j - i, nThreads, 16, &Body::run, &ctx, 0);
    i = j;
  }
  // The serial commit loop does not touch ops_TheActiveElement; neither may this.
  ops_TheActiveElement = activeBefore;
  return true;
#endif
}


int
Domain::update(double newTime, double dT)
{
  this->applyLoad(newTime);
  this->update();

  return 0;
}


int
Domain::updateParameter(int tag, int value)
{
  // get the object from the container 
  TaggedObject *mc = theParameters->getComponentPtr(tag);
  
  // if not there return 0
  if (mc == 0) 
      return 0;

  // convert to a parameter & update
  Parameter *result = (Parameter *)mc;
  int res = result->update(value);

  return res;
}

int
Domain::updateParameter(int tag, double value)
{
  // remove the object from the container    
  TaggedObject *mc = theParameters->getComponentPtr(tag);
  
  // if not there return 0
  if (mc == 0) {
	  opserr << "Domain::updateParameter(int tag, double value) - parameter with tag not present\n";
      return 0;
  }

  Parameter *theParam = (Parameter *)mc;
  int res =  theParam->update(value);
  return res;
}


int
Domain::analysisStep(double dT)
{
  return 0;
}

int
Domain::eigenAnalysis(int nuMode, bool generalized, bool findSmallest)
{
  return 0;
}



int
Domain::setEigenvalues(const Vector &theValues)
{
  // make sure the eigen value vector is large enough
  if (theEigenvalues == 0 || theEigenvalues->Size() != theValues.Size()) {
    
    // if not zero delete the old and create a new one
    if (theEigenvalues != 0)
      delete theEigenvalues;

    // create the new vector
    theEigenvalues = new Vector(theValues);
  } else

    // otherwise just a straight assignment
    *theEigenvalues = theValues;


  // now set the time at which eigen values were determined to be current domain time
  theEigenvalueSetTime = this->getCurrentTime();

  return 0;
}


const Vector &
Domain::getEigenvalues(void) 
{
  // ensure the eigen values were set
  if (theEigenvalues == 0) {
    opserr << "Domain::getEigenvalues - Eigenvalues were never set\n";
    exit(-1);
  }

  return *theEigenvalues;
}  

double 
Domain::getTimeEigenvaluesSet(void) 
{
  return theEigenvalueSetTime;
}

void Domain::setModalProperties(const DomainModalProperties& dmp)
{
    if (theModalProperties) {
        *theModalProperties = dmp;
    }
    else {
        theModalProperties = new DomainModalProperties(dmp);
    }
}

void Domain::unsetModalProperties(void)
{
    if (theModalProperties) {
        delete theModalProperties;
        theModalProperties = nullptr;
    }
}

int Domain::getModalProperties(DomainModalProperties &dmp) const
{
    if (theModalProperties == 0) {
      opserr << "Domain::getModalProperties - DomainModalProperties were never set" << endln;
      return -1;
    }
    else {
      dmp = *theModalProperties;
      return 0;
    }
}

int
Domain::setModalDampingFactors(Vector *theValues, bool inclMatrix)
{
  // if theValues == 0, turn off modal damping
  if (theValues == 0) {
    if (theModalDampingFactors != 0)
      delete theModalDampingFactors;
    theModalDampingFactors = 0;
    inclModalMatrix = inclMatrix;
    return 0;
  }

  // make sure the eigen value vector is large enough
  if (theModalDampingFactors == 0 || theModalDampingFactors->Size() != theValues->Size()) {
    if (theModalDampingFactors != 0)
      delete theModalDampingFactors;
    theModalDampingFactors = new Vector(*theValues);
  } else {
    *theModalDampingFactors = *theValues;
  }

  inclModalMatrix = inclMatrix;

  return 0;
}

const Vector *
Domain::getModalDampingFactors(void)
{
  return theModalDampingFactors;
}

bool
Domain::inclModalDampingMatrix(void)
{
  return inclModalMatrix;
}

void
Domain::setDomainChangeStamp(int newStamp)
{
    currentGeoTag = newStamp;
}


void
Domain::domainChange(void)
{
    hasDomainChangedFlag = true;
}


bool 
Domain::getDomainChangeFlag(void)
{
  return hasDomainChangedFlag;
}


int
Domain::hasDomainChanged(void)
{	
    // if the flag indicating the domain has changed since the
    // last call to this method has changed, increment the integer
    // and reset the flag
    bool result = hasDomainChangedFlag;
    hasDomainChangedFlag = false;
    if (result == true) {
	currentGeoTag++;
	nodeGraphBuiltFlag = false;
	eleGraphBuiltFlag = false;
    }

    // return the integer so user can determine if domain has changed 
    // since their last call to this method
    return currentGeoTag;
}


void
Domain::Print(OPS_Stream &s, int flag) 
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {

    s << "\t\"properties\": {\n";

    OPS_printUniaxialMaterial(s, flag);
    s << ",\n";   
    OPS_printNDMaterial(s, flag);
    s << ",\n";
    OPS_printSectionForceDeformation(s, flag);
    s << ",\n";   
    OPS_printCrdTransf(s, flag);      

    s << "\n\t},\n";
	s << "\t\"geometry\": {\n";

    int numToPrint = theNodes->getNumComponents();
    NodeIter &theNodess = this->getNodes();
    Node *theNode;
    int numPrinted = 0;
    s << "\t\t\"nodes\": [\n";
    while ((theNode = theNodess()) != 0) {    
      theNode->Print(s, flag);
      numPrinted += 1;
      if (numPrinted < numToPrint)
	s << ",\n";
      else
	s << "\n";
    }
    s<<"\t\t],\n";


    Element *theEle;
    ElementIter &theElementss = this->getElements();
    numToPrint = theElements->getNumComponents();
    numPrinted = 0;
    s << "\t\t\"elements\": [\n";
    while ((theEle = theElementss()) != 0) {
      theEle->Print(s, flag);
      numPrinted += 1;
      if (numPrinted < numToPrint)
	s << ",\n";
      else
	s << "\n";
      }
	s<<"\t\t]\n";

	s << "\t}\n";
	s << "}\n";
    s << "}\n";

	return;
  }
  
  s << "Current Domain Information\n";
  s << "\tCurrent Time: " << currentTime << endln;
  s << "\tCommitted Time: " << committedTime << endln;
  s << "NODE DATA: NumNodes: " << theNodes->getNumComponents() << "\n";
  theNodes->Print(s, flag);
  
  s << "ELEMENT DATA: NumEle: " << theElements->getNumComponents() << "\n";
  theElements->Print(s, flag);
  
  s << "\nSP_Constraints: numConstraints: " << theSPs->getNumComponents() << "\n";
  theSPs->Print(s, flag);
  
  s << "\nPressure_Constraints: numConstraints: " << thePCs->getNumComponents() << "\n";
  thePCs->Print(s, flag);
  
  s << "\nMP_Constraints: numConstraints: " << theMPs->getNumComponents() << "\n";
  theMPs->Print(s, flag);
  
  s << "\nEQ_Constraints: numConstraints: " << theEQs->getNumComponents() << "\n";
  theMPs->Print(s, flag);
  
  s << "\nLOAD PATTERNS: numPatterns: " << theLoadPatterns->getNumComponents() << "\n\n";
  theLoadPatterns->Print(s, flag);
  
  s << "\nPARAMETERS: numParameters: " << theParameters->getNumComponents() << "\n\n";
  theParameters->Print(s, flag);
}


void Domain::Print(OPS_Stream &s, ID *nodeTags, ID *eleTags, int flag)
{
  if (nodeTags != 0) {
    int numNodes = nodeTags->Size();
    for (int i=0; i<numNodes; i++) {
      int nodeTag = (*nodeTags)(i);
      TaggedObject *theNode = theNodes->getComponentPtr(nodeTag);
      if (theNode != 0)
	theNode->Print(s, flag);
    }
  }

  if (eleTags != 0) {
    int numEle = eleTags->Size();
    for (int i=0; i<numEle; i++) {
      int eleTag = (*eleTags)(i);
      TaggedObject *theEle = theElements->getComponentPtr(eleTag);
      if (theEle != 0)
	theEle->Print(s, flag);
    }
  }
}

OPS_Stream &operator<<(OPS_Stream &s, Domain &M)
{
  M.Print(s);
  return s;
}


int
Domain::addRecorder(Recorder &theRecorder)
{
  if (theRecorder.setDomain(*this) != 0) {
    opserr << "Domain::addRecorder() - recorder could not be added\n";
    return -1;
  }

  for (int i=0; i<numRecorders; i++) {
    if (theRecorders[i] == 0) {
      theRecorders[i] = &theRecorder;
      return 0;
    }
  }

  Recorder **newRecorders = new Recorder *[numRecorders + 1]; 
  if (newRecorders == 0) {
    opserr << "Domain::addRecorder() - could not add ran out of memory\n";
    return -1;
  }
  
  for (int i=0; i<numRecorders; i++)
    newRecorders[i] = theRecorders[i];
  newRecorders[numRecorders] = &theRecorder;
  
  if (theRecorders != 0)
    delete [] theRecorders;
  
  theRecorders = newRecorders;
  numRecorders++;
  return 0;
}


int
Domain::removeRecorders(void)
{
    for (int i=0; i<numRecorders; i++)  
      if (theRecorders[i] != 0)
	delete theRecorders[i];
    
    if (theRecorders != 0) {
      delete [] theRecorders;
    }
  
    theRecorders = 0;
    numRecorders = 0;
    return 0;
}

int Domain::flushRecorders() {
    for (int i = 0; i < numRecorders; i++) {
      if (theRecorders[i] != 0) {
      theRecorders[i]->flush();
      }
    }
    return 0;
}

int
Domain::removeRecorder(int tag)
{
  for (int i=0; i<numRecorders; i++) {
    if (theRecorders[i] != 0) {
      if (theRecorders[i]->getTag() == tag) {
	delete theRecorders[i];
	theRecorders[i] = 0;
	return 0;
      }
    }    
  }
  
  return -1;
}




int  
Domain::addRegion(MeshRegion &theRegion)
{
    MeshRegion **newRegions = new MeshRegion *[numRegions + 1]; 
    if (newRegions == 0) {
	opserr << "Domain::addRegion() - could not add ran out of memory\n";
	return -1;
    }
    
    for (int i=0; i<numRegions; i++)
	newRegions[i] = theRegions[i];
    newRegions[numRegions] = &theRegion;
    theRegion.setDomain(this);
    if (theRegions != 0)
      delete [] theRegions;
    
    theRegions = newRegions;
    numRegions++;
    return 0;
}

MeshRegion *
Domain::getRegion(int tag)
{
    for (int i=0; i<numRegions; i++)
      if (theRegions[i]->getTag() == tag)
	return theRegions[i];

    return 0;
}

void
Domain::getRegionTags(ID& rtags) const
{
    rtags.resize(numRegions);
    for(int i=0; i<numRegions; i++) {
        rtags(i) = theRegions[i]->getTag();
    }

}

// Ladruno (ADR-39): attach/replace the optional contact engine (takes ownership).
void
Domain::setLadrunoContactDomain(LadrunoContactDomain *cd)
{
    if (theContactDomain != 0 && theContactDomain != cd)
        delete theContactDomain;
    theContactDomain = cd;
}

typedef map<int, int> MAP_INT;
typedef MAP_INT::value_type   MAP_INT_TYPE;
typedef MAP_INT::iterator     MAP_INT_ITERATOR;

typedef map<int, ID *> MAP_ID;
typedef MAP_ID::value_type   MAP_ID_TYPE;
typedef MAP_ID::iterator     MAP_ID_ITERATOR;


int 
Domain::buildEleGraph(Graph *theEleGraph)
{
   // see if quick return
    int numVertex = this->getNumElements();
    if (numVertex == 0)
        return 0;

    //
    // iterate over the lements of the domain
    //  create a vertex with a unique tag for each element
    //  also create a map to hold element tag - vertex tag mapping
    //

    MAP_INT theEleToVertexMap;
    MAP_INT_ITERATOR theEleToVertexMapEle;

    Element *theEle;
    ElementIter &theElements = this->getElements();
    int count = START_VERTEX_NUM;
    while ((theEle = theElements()) != 0) {
      int eleTag = theEle->getTag();
      Vertex *vertexPtr = new Vertex(count, eleTag);

      if (vertexPtr == 0) {
        opserr << "WARNING Domain::buildEleGraph - Not Enough Memory to create the " << count << " vertex\n";
        return -1;
      }

      theEleGraph->addVertex(vertexPtr);
      theEleToVertexMapEle = theEleToVertexMap.find(eleTag);
      if (theEleToVertexMapEle == theEleToVertexMap.end()) {
        theEleToVertexMap.insert(MAP_INT_TYPE(eleTag, count));

        // check if successfully added
        theEleToVertexMapEle = theEleToVertexMap.find(eleTag);
        if (theEleToVertexMapEle == theEleToVertexMap.end()) {
          opserr << "Domain::buildEleGraph - map STL failed to add object with tag : " << eleTag << endln;
          return false;
        }

        count++;
      }
    }

    //
    // We now need to determine which elements are associated with each node.
    // As this info is not in the Node interface we must build it;
    //
    // again we will use an stl map, index will be nodeTag, object will be Vertex
    // do using vertices for each node, when we addVertex at these nodes we
    // will not be adding vertices but element tags.
    //

    MAP_ID theNodeToVertexMap;
    MAP_ID_ITERATOR theNodeEle;

    Node *nodPtr;

    // now create the vertices with a reference equal to the node number.
    // and a tag which ranges from 0 through numVertex-1 and placed in
    // theNodeTagVertices at a position equal to the node's tag.

    NodeIter &theNodes = this->getNodes();
    while ((nodPtr = theNodes()) != 0) {
      int nodeTag = nodPtr->getTag();
      ID *eleTags = new ID(0, 4);

      if (eleTags == 0) {
        opserr << "WARNING Domain::buildEleGraph - Not Enough Memory to create the " << count << " vertex\n";
        return -1;
      }

      theNodeEle = theNodeToVertexMap.find(nodeTag);
      if (theNodeEle == theNodeToVertexMap.end()) {
        theNodeToVertexMap.insert(MAP_ID_TYPE(nodeTag, eleTags));

        // check if successfully added
        theNodeEle = theNodeToVertexMap.find(nodeTag);
        if (theNodeEle == theNodeToVertexMap.end()) {
          opserr << "Domain::buildEleGraph - map STL failed to add object with tag : " << nodeTag << endln;
          return false;
        }
      }
    }

    // now add the the Elements to the node vertices

    ElementIter &eleIter3 = this->getElements();

    while((theEle = eleIter3()) != 0) {
      int eleTag = theEle->getTag();
      const ID &id = theEle->getExternalNodes();

      int size = id.Size();
      for (int i=0; i<size; i++) {
        int nodeTag = id(i);

        MAP_ID_ITERATOR theNodeEle;
        theNodeEle = theNodeToVertexMap.find(nodeTag);
        if (theNodeEle == theNodeToVertexMap.end()) {
          return -1;
        } else {
          ID *theNodeEleTags = (*theNodeEle).second;
          theNodeEleTags->insert(eleTag);
        }
      }
    }

    //
    // now add the edges to the vertices of our element graph;
    // this is done by looping over the Node vertices, getting their
    // Adjacenecy and adding edges between elements with common nodes
    //

    MAP_ID_ITERATOR currentComponent;
    currentComponent = theNodeToVertexMap.begin();
    while (currentComponent != theNodeToVertexMap.end()) {
      ID *id = (*currentComponent).second;

      int size = id->Size();
      for (int i=0; i<size; i++) {
        int eleTag1 = (*id)(i);

        theEleToVertexMapEle = theEleToVertexMap.find(eleTag1);
        if (theEleToVertexMapEle != theEleToVertexMap.end()) {
          int vertexTag1 = (*theEleToVertexMapEle).second;

          for (int j=0; j<size; j++)
            if (i != j) {
	      int eleTag2 = (*id)(j);
              theEleToVertexMapEle = theEleToVertexMap.find(eleTag2);
              if (theEleToVertexMapEle != theEleToVertexMap.end()) {
                int vertexTag2 = (*theEleToVertexMapEle).second;

                // addEdge() adds for both vertices - do only once

                if (vertexTag1 > vertexTag2) {
                  theEleGraph->addEdge(vertexTag1,vertexTag2);
		  theEleGraph->addEdge(vertexTag2,vertexTag1);
		}
              }
            }
        }
      }
      currentComponent++;
    }

    // clean up - delete the ID's associated with the nodes
    currentComponent = theNodeToVertexMap.begin();
    while (currentComponent != theNodeToVertexMap.end()) {
      delete (*currentComponent).second;
      currentComponent++;
    }

    return 0;

}

int
Domain::buildNodeGraph(Graph *theNodeGraph)
{
    int numVertex = this->getNumNodes();

    if (numVertex == 0) {
	return 0;
    }	
	
    Node *nodPtr;
    MAP_INT theNodeTagVertices;

    // now create the vertices with a reference equal to the node number.
    // and a tag which ranges from START_VERTEX_NUM through 
    // numNodes+START_VERTEX_NUM

    NodeIter &nodeIter2 = this->getNodes();
    int count = START_VERTEX_NUM;
    while ((nodPtr = nodeIter2()) != 0) {
	int nodeTag = nodPtr->getTag();
	Vertex *vertexPtr = new Vertex(count,nodeTag);

	if (vertexPtr == 0) {
	    opserr << "WARNING Domain::buildNodeGraph";
	    opserr << " - Not Enough Memory to create ";
	    opserr << count << "th Vertex\n";
	    return -1;
	}

	// add the vertex to the graph
	theNodeGraph->addVertex(vertexPtr);
	theNodeTagVertices[nodeTag] = count++;
    }

    // now add the edges, by looping over the Elements, getting their
    // IDs and adding edges between all elements who share a node.
    
    Element *elePtr;
    ElementIter &eleIter = this->getElements();

    while((elePtr = eleIter()) != 0) {
	const ID &id = elePtr->getExternalNodes();

	int size = id.Size();
	for (int i=0; i<size; i++) {
	    int node1 = id(i);
	    int vertexTag1 = theNodeTagVertices[node1];
	    
	    for (int j=0; j<size; j++) 
		if (i != j) {

		    int node2 = id(j);
		    int vertexTag2 = theNodeTagVertices[node2];
		    
		    // addEdge() adds for both vertices - do only once
		    if (vertexTag1 > vertexTag2) 
			theNodeGraph->addEdge(vertexTag1,vertexTag2);
		}
	}
    }
    return 0;
}

int 
Domain::sendSelf(int cTag, Channel &theChannel)
{
  // update the commitTag and currentGeoTag
  commitTag = cTag;

  this->hasDomainChanged();

  // first we send info about the current domain flag and the number of
  // elements, nodes, constraints and load patterns currently in the domain
  int numEle, numNod, numSPs, numPCs, numMPs, numEQs, numLPs, numParam;
  numNod = theNodes->getNumComponents();
  numEle = theElements->getNumComponents();
  numSPs = theSPs->getNumComponents();
  numPCs = thePCs->getNumComponents();
  numMPs = theMPs->getNumComponents();  
  numEQs = theEQs->getNumComponents();  
  numLPs = theLoadPatterns->getNumComponents();
  numParam = theParameters->getNumComponents();

  // Ladruno (ADR-78 P2): 17 -> 19. Slot 17 carries the packed size of the contact
  // engine's DEFINITIONS Vector (0 = no engine / nothing declared), slot 18 its
  // dbTag, so the receiver can size + locate the recv. The Vector itself goes out
  // at the very end of this method (after the Parameters), UNguarded by the geoTag
  // block -- symmetric with recvSelf, which reads the size from THIS commit's
  // domainData every time. Fork<->fork streams only; a contact-free model ships 4
  // extra bytes of ID and nothing else.
  int contactSize = (theContactDomain != 0) ? theContactDomain->defsPackedSize() : 0;
  if (contactSize > 0 && dbContact == 0)
    dbContact = theChannel.getDbTag();

  ID domainData(19);
  domainData(0) = currentGeoTag;
  domainData(1) = numNod;
  domainData(2) = numEle;
  domainData(3) = numSPs;
  domainData(13) = numPCs;
  domainData(4) = numMPs;
  domainData(15) = numEQs;
  domainData(5) = numLPs;
  domainData(11) = numParam;
  domainData(17) = contactSize;   // Ladruno: ADR-78 P2
  domainData(18) = dbContact;     // Ladruno: ADR-78 P2
  // Ladruno WP-209: m_loadConstActive rides as a flag bit of slot 17 instead of a
  // 20th slot. The header stays ID(19), so a database written before WP-209 (whose
  // records are keyed by size: db.IDs.19.*) still restores, with the bit clear =
  // load not constant, the pre-WP-209 behaviour.
  if (m_loadConstActive)
    domainData(17) |= LADRUNO_DOMAIN_LOADCONST_BIT;

  // add the database tag for the ID's storing node, element, constraints
  // and loadpattern data into domainData
  // NOTE: if these still 0 get new ones from the channel
  if (dbNod == 0) {
    dbNod = theChannel.getDbTag();
    dbEle = theChannel.getDbTag();
    dbSPs = theChannel.getDbTag();
    dbPCs = theChannel.getDbTag();
    dbMPs = theChannel.getDbTag();
    dbEQs = theChannel.getDbTag();
    dbLPs = theChannel.getDbTag();
    dbParam = theChannel.getDbTag();
  } 

  domainData(6) = dbNod;
  domainData(7) = dbEle;
  domainData(8) = dbSPs;
  domainData(14) = dbPCs;
  domainData(9) = dbMPs;
  domainData(16) = dbEQs;
  domainData(10) = dbLPs;
  domainData(12) = dbParam;

  if (theChannel.sendID(theDbTag, commitTag, domainData) < 0) {
    opserr << "Domain::send - channel failed to send the initial ID\n";
    return -1;
  }    

  // send the time information
  Vector domainTime(1);
  domainTime(0) = committedTime;

  if (theChannel.sendVector(theDbTag, commitTag, domainTime) < 0) {
    opserr << "Domain::send - channel failed to send the time Vector\n";
    return -2;
  }    

  // now check if data defining the objects in the domain needs to be sent 
  // NOTE THIS APPROACH MAY NEED TO CHANGE FOR VERY LARGE PROBLEMS IF CHANNEL CANNOT
  // HANDLE VERY LARGE ID OBJECTS.

  /*
  if (theChannel.isDatastore() == 1) {
    static ID theLastSendTag(1);
    if (theChannel.recvID(0,0,theLastSendTag) == 0)
      lastGeoSendTag = theLastSendTag(0);
    else
      lastGeoSendTag = -1;
  }
  */

  if (lastChannel != theChannel.getTag() || lastGeoSendTag != currentGeoTag) {

    lastChannel = theChannel.getTag();
    
    //
    // into an ID we are gonna place the class and db tags for each node so can rebuild
    // this ID we then send to the channel
    //

    // create the ID and get the node iter
    if (numNod != 0) {
      ID nodeData(numNod*2);
      Node *theNode;
      NodeIter &theNodes = this->getNodes();
      int loc =0;

      // loop over nodes in domain adding their classTag and dbTag to the ID
      while ((theNode = theNodes()) != 0) {
	nodeData(loc) = theNode->getClassTag();
	int dbTag = theNode->getDbTag();
	
	// if dbTag still 0 get one from Channel; 
	// if this tag != 0 set the dbTag in node
	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theNode->setDbTag(dbTag);
	}
      
	nodeData(loc+1) = dbTag;
	loc+=2;
      }    

      // now send the ID
      if (theChannel.sendID(dbNod, currentGeoTag, nodeData) < 0) {
	opserr << "Domain::send - channel failed to send the node ID\n";
	return -2;
      }
    }

    // we do the same for elements as we did for nodes above .. see comments
    // for nodes if you can't figure what's going on!

    if (numEle != 0) {
      ID elementData(numEle*2);
      Element *theEle;
      ElementIter &theElements = this->getElements();
      int loc = 0;
    
      while ((theEle = theElements()) != 0) {
	elementData(loc) = theEle->getClassTag();
	int dbTag = theEle->getDbTag();

	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theEle->setDbTag(dbTag);
	}
      
	elementData(loc+1) = dbTag;
	loc+=2;
      }

      // now send the ID
      if (theChannel.sendID(dbEle, currentGeoTag, elementData) < 0) {
	opserr << "Domain::send - channel failed to send the element ID\n";
	return -3;
      }
    }

    // we do the same for SP_Constraints as for Nodes above .. see comments
    // for nodes if you can't figure what's going on!    
    
    if (numSPs != 0) {
      ID spData(numSPs*2);
      SP_Constraint *theSP;
      SP_ConstraintIter &theSPs = this->getSPs();
      int loc = 0;
    
      while ((theSP = theSPs()) != 0) {
	spData(loc) = theSP->getClassTag();
	int dbTag = theSP->getDbTag();

	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theSP->setDbTag(dbTag);
	}
	
	spData(loc+1) = dbTag;
	loc+=2;
      }    

      if (theChannel.sendID(dbSPs, currentGeoTag, spData) < 0) {
	opserr << "Domain::send - channel failed to send the SP_Constraint ID\n";
	return -4;
      }
    }

    // we do the same for Pressure_Constraints as for Nodes above .. see comments
    // for nodes if you can't figure what's going on!    
    
    if (numPCs != 0) {
        ID pData(numPCs*2);
        Pressure_Constraint *thePC;
        Pressure_ConstraintIter &thePCs = this->getPCs();
        int loc = 0;
    
        while ((thePC = thePCs()) != 0) {
            pData(loc) = thePC->getClassTag();
            int dbTag = thePC->getDbTag();

            if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
                dbTag = theChannel.getDbTag();
                if (dbTag != 0)
                    thePC->setDbTag(dbTag);
            }
	
            pData(loc+1) = dbTag;
            loc+=2;
        }    
        
        if (theChannel.sendID(dbPCs, currentGeoTag, pData) < 0) {
            opserr << "Domain::send - channel failed to send the Pressure_Constraint ID\n";
            return -4;
        }
    }

    // we do the same for MP_Constraints as for Nodes above .. see comments
    // for nodes if you can't figure what's going on!    
    
    if (numMPs != 0) {
      ID mpData(numMPs*2);
      MP_Constraint *theMP;
      MP_ConstraintIter &theMPs = this->getMPs();
      int loc = 0;
    
      while ((theMP = theMPs()) != 0) {
	mpData(loc) = theMP->getClassTag();
	int dbTag = theMP->getDbTag();
	
	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theMP->setDbTag(dbTag);
	}
      
	mpData(loc+1) = dbTag;
	loc+=2;
      }    

      if (theChannel.sendID(dbMPs, currentGeoTag, mpData) < 0) {
	opserr << "Domain::send - channel failed to send the MP_Constraint ID\n";
	return -5;
      }
    }

    // we do the same for EQ_Constraints as for Nodes above .. see comments
    // for nodes if you can't figure what's going on!    
    
    if (numEQs != 0) {
      ID eqData(numEQs*2);
      EQ_Constraint *theEQ;
      EQ_ConstraintIter &theEQs = this->getEQs();
      int loc = 0;
    
      while ((theEQ = theEQs()) != 0) {
	eqData(loc) = theEQ->getClassTag();
	int dbTag = theEQ->getDbTag();
	
	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theEQ->setDbTag(dbTag);
	}
      
	eqData(loc+1) = dbTag;
	loc+=2;
      }    

      if (theChannel.sendID(dbEQs, currentGeoTag, eqData) < 0) {
	opserr << "Domain::send - channel failed to send the EQ_Constraint ID\n";
	return -5;
      }
    }

    // we do the same for LoadPatterns as we did for Nodes above .. see comments
    // for nodes if you can't figure what's going on!    


    if (numLPs != 0) {
      ID lpData(numLPs*2);
      LoadPattern *theLP;
      LoadPatternIter &theLPs = this->getLoadPatterns();
      int loc = 0;
    
      while ((theLP = theLPs()) != 0) {
	lpData(loc) = theLP->getClassTag();
	int dbTag = theLP->getDbTag();

	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theLP->setDbTag(dbTag);
	}
      
	lpData(loc+1) = dbTag;
	loc+=2;
      }    

      if (theChannel.sendID(dbLPs, currentGeoTag, lpData) < 0) {
	opserr << "Domain::send - channel failed to send the LoadPattern ID\n";
	return -6;
      }    
    }

    if (numParam != 0) {
      ID paramData(numParam*2);
      Parameter *theP;
      ParameterIter &theParameters = this->getParameters();
      int loc = 0;
    
      while ((theP = theParameters()) != 0) {
	paramData(loc) = theP->getClassTag();
	int dbTag = theP->getDbTag();

	if (dbTag == 0) {// go get a new tag and setDbTag in ele if this not 0 
	  dbTag = theChannel.getDbTag();
	  if (dbTag != 0)
	    theP->setDbTag(dbTag);
	}
      
	paramData(loc+1) = dbTag;
	loc+=2;
      }    

      if (theChannel.sendID(dbParam, currentGeoTag, paramData) < 0) {
	opserr << "Domain::send - channel failed to send the Parameter ID\n";
	return -7;
      }    
  }
    // now so that we don't do this next time if nothing in the domain has changed
    lastGeoSendTag = currentGeoTag;
    /*
    if (theChannel.isDatastore() == 1) {
      static ID theLastSendTag(1);
      theLastSendTag(0) = lastGeoSendTag;
      theChannel.sendID(0,0, theLastSendTag);
    }
    */
  }

  //
  // now we invoke sendSelf on each of the objects .. 
  // NOTE: don't have to set the dbTags of the objects as just done this above
  //

  // send the nodes
  Node *theNode;
  NodeIter &theNodes = this->getNodes();
  while ((theNode = theNodes()) != 0) {
    if (theNode->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - node with tag " << theNode->getTag() << " failed in sendSelf\n";
      return -7;
    }
  }

  // send the elements
  Element *theEle;
  ElementIter &theElements = this->getElements();
  while ((theEle = theElements()) != 0) {
    if (theEle->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - element with tag " << theEle->getTag() << " failed in sendSelf\n";
      return -8;
    }
  }

  // send the single point constraints
  SP_Constraint *theSP;
  SP_ConstraintIter &theSPs = this->getSPs();
  while ((theSP = theSPs()) != 0) {
    if (theSP->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - SP_Constraint with tag " << theSP->getTag() << " failed in sendSelf\n";
      return -9;
    }
  }

  // send the pressure constraints
  Pressure_Constraint *thePC;
  Pressure_ConstraintIter &thePCs = this->getPCs();
  while ((thePC = thePCs()) != 0) {
      if (thePC->sendSelf(commitTag, theChannel) < 0) {
          opserr << "Domain::send - Pressure_Constraint with tag " << thePC->getTag() << " failed in sendSelf\n";
          return -9;
      }
  }
  
  // send the multi point constraints
  MP_Constraint *theMP;
  MP_ConstraintIter &theMPs = this->getMPs();
  while ((theMP = theMPs()) != 0) {
    if (theMP->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - MP_Constraint with tag " << theMP->getTag() << " failed in sendSelf\n";
      return -10;
    }
  }    

  // send the equation constraints
  EQ_Constraint *theEQ;
  EQ_ConstraintIter &theEQs = this->getEQs();
  while ((theEQ = theEQs()) != 0) {
    if (theEQ->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - EQ_Constraint with tag " << theEQ->getTag() << " failed in sendSelf\n";
      return -10;
    }
  }    

  // send the load patterns
  LoadPattern *theLP;
  LoadPatternIter &theLPs = this->getLoadPatterns();
  while ((theLP = theLPs()) != 0) {
    if (theLP->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - LoadPattern with tag " << theLP->getTag() << " failed in sendSelf\n";
      return -11;
    }
  }  

  // send the parameters
  Parameter *theParam;
  ParameterIter &theParams = this->getParameters();
  while ((theParam = theParams()) != 0) {
    if (theParam->sendSelf(commitTag, theChannel) < 0) {
      opserr << "Domain::send - Parameter with tag " << theParam->getTag() << " failed in sendSelf\n";
      return -12;
    }
  }

  // Ladruno (ADR-78 P2): ship the contact engine's definitions (size advertised in
  // domainData(17) above; 0 = nothing sent, byte-identical stream shape otherwise).
  if (contactSize > 0) {
    if (theContactDomain->sendSelf(commitTag, theChannel, dbContact) < 0) {
      opserr << "Domain::send - the contact engine failed in sendSelf\n";
      return -13;
    }
  }

  // if get here we were successful
  return commitTag;
}


int 
Domain::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker) 
{
  // set the commitTag in the domain to cTag & update the getTag if needed
  commitTag = cTag;
  this->hasDomainChanged();

  // first we get the data about the state of the domain for this commitTag
  // Ladruno (ADR-78 P2): 17 -> 19, matching sendSelf. Slot 17 = the packed size of
  // the contact engine's definitions Vector (0 = none), slot 18 = its dbTag; the
  // Vector itself is consumed at the very end of this method.
  // Ladruno WP-209: slot 17 also carries m_loadConstActive as the flag bit
  // LADRUNO_DOMAIN_LOADCONST_BIT (see sendSelf); strip it before using the size.
  ID domainData(19);
  if (theChannel.recvID(theDbTag, commitTag, domainData) < 0) {
    opserr << "Domain::recv - channel failed to recv the initial ID\n";
    return -1;
  }

  // recv the time information
  Vector domainTime(1);
  if (theChannel.recvVector(theDbTag, commitTag, domainTime) < 0) {
    opserr << "Domain::send - channel failed to recv thetime Vector\n";
    return -1;
  }    

  currentTime = domainTime(0);
  committedTime = currentTime;
  m_loadConstActive = (domainData(17) & LADRUNO_DOMAIN_LOADCONST_BIT) != 0; // Ladruno WP-209

  // 
  // now if the currentGeoTag does not agree with what's in the domain
  // we must wipe everything in the domain and recreate the domain based on the info from the channel
  //

  /*
  if (theChannel.isDatastore() == 1) {
    static ID theLastSendTag(1);
    if (theChannel.recvID(0,0,theLastSendTag) == 0)
      lastGeoSendTag = theLastSendTag(0);
  }
  */

  if (currentGeoTag == 0 || lastChannel != theChannel.getTag() || domainData(0) != currentGeoTag) {

    lastChannel = theChannel.getTag();
    
    // set the currrentGeoTag
    int geoTag = domainData(0);

    int i, loc;
    int numEle, numNod, numSPs, numPCs, numMPs, numEQs, numLPs;

    // if receiving set lastGeoSendTag to be equal to currentGeoTag 
    // at time all the data was sent if not we must clear out the objects and rebuild
    lastGeoSendTag = domainData(0);

    // Ladruno WP-306 (#1301): a database restore that lands here rebuilds the Domain from the
    // record, as `wipe` + restore would: clearAll() deletes the user's Parameters and recorders,
    // and neither is in a database (Parameter::sendSelf is a no-op; recorders are never sent).
    // Say so once, naming what is about to go, instead of dropping it silently. The text is
    // FE-neutral (any deck can land here); the MPM consequence -- a soil stage switch is a
    // Parameter -- is in the MPM guide. Print only; nothing else changes. Mutant RSTSILENT skips it.
    // removeRecorder() nulls a slot without shrinking numRecorders: count the live ones.
    int liveRecorders = 0;
    for (int r = 0; r < numRecorders; r++)
      if (theRecorders[r] != 0) liveRecorders++;
    if (theChannel.isDatastore() == 1 && LADRUNO_MUTATE_MPM != LADRUNO_MUT_RSTSILENT &&
        (this->getNumParameters() > 0 || liveRecorders > 0)) {
      opserr << "WARNING Domain::recvSelf -- this restore rebuilds the Domain as `wipe` does (the"
                " Domain differs from the saved one: the model changed since the save, another"
                " `database` was opened, or this is the first restore in this process): it deletes "
             << this->getNumParameters() << " Parameter(s)";
      if (this->getNumParameters() > 0) {
        opserr << " (tags";
        Parameter *theParam;
        ParameterIter &theParams = this->getParameters();
        while ((theParam = theParams()) != 0)
          opserr << " " << theParam->getTag();
        opserr << ")";
      }
      opserr << " and " << liveRecorders << " recorder(s). Parameters and recorders are not in a"
                " database: re-issue them after the restore\n";
    }

    // clear out the all the components in the current domain
    this->clearAll();

    currentTime = domainTime(0);
    committedTime = currentTime;
    m_loadConstActive = (domainData(17) & LADRUNO_DOMAIN_LOADCONST_BIT) != 0; // Ladruno WP-209

    // 
    // now we rebuild the nodes
    //
    
    // first get the information from the domainData about the nodes
    numNod = domainData(1);
    dbNod = domainData(6);
    
    if (numNod != 0) {
      ID nodeData(2*numNod);

      // now receive the ID about the nodes, class tag and dbTags
      if (theChannel.recvID(dbNod, geoTag, nodeData) < 0) {
	opserr << "Domain::recv - channel failed to recv the node ID\n";
	return -2;
      }

      // now for each node we 1) get a new node of the correct type from the ObjectBroker
      // 2) ensure the node exists and set it's dbTag, 3) we invoke recvSelf on this new 
      // blank node and 4) add this node to the domain
      loc = 0;
      for (i=0; i<numNod; i++) {
	int classTag = nodeData(loc);
	int dbTag = nodeData(loc+1);
      
	Node *theNode = theBroker.getNewNode(classTag);

	if (theNode == 0) {
	  opserr << "Domain::recv - cannot create node with classTag " << classTag << endln;
	  return -2;
	}			

	theNode->setDbTag(dbTag);
      
	if (theNode->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - node with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addNode(theNode) == false) {
	  opserr << "Domain::recv - could not add node with tag " << theNode->getTag() << " into domain\n!";
	  return -3;
	}			

	loc+=2;
      }
    }

    // 
    // now we rebuild the elements .. same as nodes above .. see above if can't understand!!
    //
    
    numEle = domainData(2);
    dbEle = domainData(7);

    if (numEle != 0) {
      ID eleData(2*numEle);

      if (theChannel.recvID(dbEle, geoTag, eleData) < 0) {
	opserr << "Domain::recv - channel failed to recv the Ele ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numEle; i++) {
	int classTag = eleData(loc);
	int dbTag = eleData(loc+1);
      
	Element *theEle = theBroker.getNewElement(classTag);
	if (theEle == 0) {
	  opserr << "Domain::recv - cannot create element with classTag " << classTag << endln;
	  return -2;
	}			
	theEle->setDbTag(dbTag);
      
	if (theEle->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - Ele with dbTag " << dbTag << " failed in recvSelf()\n";
	  return -2;
	}			

	if (this->addElement(theEle) == false) {
	  opserr << "Domain::recv - could not add Ele with tag " << theEle->getTag() << " into domain!\n";
	  return -3;
	}			

	loc+=2;
      }
    }

    // 
    // now we rebuild the SP_Constraints .. same as nodes above .. see above if can't understand!!
    //
    
    numSPs = domainData(3);
    dbSPs = domainData(8);
    if (numSPs != 0) {
      ID spData(2*numSPs);

      if (theChannel.recvID(dbSPs, geoTag, spData) < 0) {
	opserr << "Domain::recv - channel failed to recv the SP_Constraints ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numSPs; i++) {
	int classTag = spData(loc);
	int dbTag = spData(loc+1);
      
	SP_Constraint *theSP = theBroker.getNewSP(classTag);
	if (theSP == 0) {
	  opserr << "Domain::recv - cannot create SP_Constraint with classTag " << classTag << endln;
	  return -2;
	}			
	theSP->setDbTag(dbTag);
      
	if (theSP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - SP_Constraint with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addSP_Constraint(theSP) == false) {
	  opserr << "Domain::recv - could not add SP_Constraint with tag " << theSP->getTag() << " into domain!\n";
	  return -3;
	}			

	loc+=2;
      }
    }


    // 
    // now we rebuild the Pressure_Constraints .. same as nodes above .. see above if can't understand!!
    //
    
    numPCs = domainData(13);
    dbPCs = domainData(14);
    if (numPCs != 0) {
      ID pData(2*numPCs);

      if (theChannel.recvID(dbPCs, geoTag, pData) < 0) {
          opserr << "Domain::recv - channel failed to recv the Pressure_Constraints ID\n";
          return -2;
      }

      loc = 0;
      for (i=0; i<numPCs; i++) {
          int classTag = pData(loc);
          int dbTag = pData(loc+1);
      
          Pressure_Constraint *thePC = theBroker.getNewPC(classTag);
          if (thePC == 0) {
              opserr << "Domain::recv - cannot create Pressure_Constraint with classTag " << classTag << endln;
              return -2;
          }			
          thePC->setDbTag(dbTag);
      
          if (thePC->recvSelf(commitTag, theChannel, theBroker) < 0) {
              opserr << "Domain::recv - Pressure_Constraint with dbTag " << dbTag << " failed in recvSelf\n";
              return -2;
          }	

          if (this->addPressure_Constraint(thePC) == false) {
              opserr << "Domain::recv - could not add Pressure_Constraint with tag " << thePC->getTag() << " into domain!\n";
              return -3;
          }			

          loc+=2;
      }
    }

    // 
    // now we rebuild the MP_Constraints .. same as nodes above .. see above if can't understand!!
    //
    
    numMPs = domainData(4);
    dbMPs = domainData(9);

    if (numMPs != 0) {
      ID mpData(2*numMPs);

      if (theChannel.recvID(dbMPs, geoTag, mpData) < 0) {
	opserr << "Domain::recv - channel failed to recv the MP_Constraints ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numMPs; i++) {
	int classTag = mpData(loc);
	int dbTag = mpData(loc+1);
      
	MP_Constraint *theMP = theBroker.getNewMP(classTag);
	if (theMP == 0) {
	  opserr << "Domain::recv - cannot create MP_Constraint with classTag " << classTag << endln;
	  return -2;
	}			
	theMP->setDbTag(dbTag);
      
	if (theMP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - MP_Constraint with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addMP_Constraint(theMP) == false) {
	  opserr << "Domain::recv - could not add MP_Constraint with tag " << theMP->getTag() << " into domain!\n";
	  return -3;
	}			
	
	loc+=2;
      }
    }

    // 
    // now we rebuild the EQ_Constraints .. same as nodes above .. see above if can't understand!!
    //
    
    numEQs = domainData(15);
    dbEQs = domainData(16);

    if (numEQs != 0) {
      ID eqData(2*numEQs);

      if (theChannel.recvID(dbEQs, geoTag, eqData) < 0) {
	opserr << "Domain::recv - channel failed to recv the EQ_Constraints ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numEQs; i++) {
	int classTag = eqData(loc);
	int dbTag = eqData(loc+1);
      
	EQ_Constraint *theEQ = theBroker.getNewEQ(classTag);
	if (theEQ == 0) {
	  opserr << "Domain::recv - cannot create EQ_Constraint with classTag " << classTag << endln;
	  return -2;
	}			
	theEQ->setDbTag(dbTag);
      
	if (theEQ->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - EQ_Constraint with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addEQ_Constraint(theEQ) == false) {
	  opserr << "Domain::recv - could not add EQ_Constraint with tag " << theEQ->getTag() << " into domain!\n";
	  return -3;
	}			
	
	loc+=2;
      }
    }

    // 
    // now we rebuild the LoadPatterns .. same as nodes above .. see above if can't understand!!
    //
    
    numLPs = domainData(5);
    dbLPs = domainData(10);

    if (numLPs != 0) {
      ID lpData(2*numLPs);
      
      if (theChannel.recvID(dbLPs, geoTag, lpData) < 0) {
	opserr << "Domain::recv - channel failed to recv the LoadPatterns ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numLPs; i++) {
	int classTag = lpData(loc);
	int dbTag = lpData(loc+1);

	LoadPattern *theLP = theBroker.getNewLoadPattern(classTag);
	if (theLP == 0) {
	  opserr << "Domain::recv - cannot create LoadPattern with classTag  " << classTag << endln;
	  return -2;
	}			
	theLP->setDbTag(dbTag);
      
	if (theLP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - LoadPattern with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addLoadPattern(theLP) == false) {
	  opserr << "Domain::recv - could not add LoadPattern with tag " << theLP->getTag() <<  " into the Domain\n";
	  return -3;
	}			

	loc+=2;
      }
    }


    int numParameters = domainData(11);
    int dbParameters = domainData(12);

    if (numParameters != 0) {
      ID paramData(2*numParameters);
      
      if (theChannel.recvID(dbParameters, geoTag, paramData) < 0) {
	opserr << "Domain::recv - channel failed to recv the Parameters ID\n";
	return -2;
      }

      loc = 0;
      for (i=0; i<numParameters; i++) {
	int classTag = paramData(loc);
	int dbTag = paramData(loc+1);

	Parameter *theParameter = theBroker.getParameter(classTag);
	if (theParameter == 0) {
	  opserr << "Domain::recv - cannot create Parameter with classTag  " << classTag << endln;
	  return -2;
	}			
	theParameter->setDbTag(dbTag);
      
	if (theParameter->recvSelf(commitTag, theChannel, theBroker) < 0) {
	  opserr << "Domain::recv - Parameter with dbTag " << dbTag << " failed in recvSelf\n";
	  return -2;
	}			

	if (this->addParameter(theParameter) == false) {
	  opserr << "Domain::recv - could not add Parameter with tag " << theParameter->getTag() <<  " into the Domain\n";
	  return -3;
	}			

	loc+=2;
      }
    }


    // set the currentGeoTag & mark domainChangeFlag as false
    // this way if restoring froma a database and domain has not changed for the analysis
    // the analysis will not have to to do a domainChanged() operation
    currentGeoTag = domainData(0);

    lastGeoSendTag = currentGeoTag;
    hasDomainChangedFlag = false;

  } else {

    // in this block .. we have the components they just have to recv themselves again
    
    Node *theNode;
    NodeIter &theNodes = this->getNodes();
    while ((theNode = theNodes()) != 0) {
      if (theNode->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - node with tag " << theNode->getTag() << " failed in recvSelf\n";
	return -7;
      }
    }

    Element *theEle;
    ElementIter &theElements = this->getElements();
    while ((theEle = theElements()) != 0) {
      if (theEle->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - element with tag " << theEle->getTag() <<  " failed in recvSelf\n";
	return -8;
      }
      theEle->update();
    }

    SP_Constraint *theSP;
    SP_ConstraintIter &theSPs = this->getSPs();
    while ((theSP = theSPs()) != 0) {
      if (theSP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - SP_Constraint with tag " << theSP->getTag() << " failed in recvSelf\n";
	return -9;
      }
    }    

    Pressure_Constraint *thePC;
    Pressure_ConstraintIter &thePCs = this->getPCs();
    while ((thePC = thePCs()) != 0) {
        if (thePC->recvSelf(commitTag, theChannel, theBroker) < 0) {
            opserr << "Domain::recv - Pressure_Constraint with tag " << thePC->getTag() << " failed in recvSelf\n";
            return -9;
        }
    }
    
    MP_Constraint *theMP;
    MP_ConstraintIter &theMPs = this->getMPs();
    while ((theMP = theMPs()) != 0) {
      if (theMP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - MP_Constraint with tag " << theMP->getTag() << " failed in recvSelf\n";
	return -10;
      }
    }    

    EQ_Constraint *theEQ;
    EQ_ConstraintIter &theEQs = this->getEQs();
    while ((theEQ = theEQs()) != 0) {
      if (theEQ->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - EQ_Constraint with tag " << theEQ->getTag() << " failed in recvSelf\n";
	return -10;
      }
    }    

    LoadPattern *theLP;
    LoadPatternIter &theLPs = this->getLoadPatterns();
    while ((theLP = theLPs()) != 0) {
      if (theLP->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - LoadPattern with tag" << theLP->getTag() << " failed in recvSelf";
	return -11;
      }
    }  

    Parameter *theParam;
    ParameterIter &theParams = this->getParameters();
    while ((theParam = theParams()) != 0) {
      if (theParam->recvSelf(commitTag, theChannel, theBroker) < 0) {
	opserr << "Domain::recv - Parameter with tag" << theParam->getTag() << " failed in recvSelf";
	return -12;
      }
    }
  }

  // Ladruno (ADR-78 P2): consume the contact engine's definitions Vector, if the
  // sender shipped one (size in domainData(17), dbTag in domainData(18)). Two cases,
  // both handled inside LadrunoContactDomain::recvSelf: an EMPTY engine (a restore
  // after clearAll, or a shipped Subdomain) rebuilds the definitions through the
  // add* choke points; a POPULATED one (the recv-again branch above) keeps its live
  // definitions and only VERIFIES the stream matches, warning loudly on divergence.
  {
    int contactSize = domainData(17) & ~LADRUNO_DOMAIN_LOADCONST_BIT; // Ladruno WP-209
    if (contactSize > 0) {
      dbContact = domainData(18);
      if (theContactDomain == 0)
        this->setLadrunoContactDomain(new LadrunoContactDomain());
      if (theContactDomain->recvSelf(commitTag, theChannel, dbContact, contactSize) < 0) {
        opserr << "Domain::recv - the contact engine failed in recvSelf\n";
        return -13;
      }
    }
  }

  // now set the domains lastGeoSendTag and currentDomainChangedFlag
  lastGeoSendTag = currentGeoTag;

  // if get here we were successful
  return 0;
}


double
Domain::getNodeDisp(int nodeTag, int dof, int &errorFlag)
{
  double result = 0.0;
  errorFlag = 0;
  Node *theNode = this->getNode(nodeTag);
  if (theNode == 0) {
    errorFlag = -1;
    return 0.0;
  }
  const Vector &disp = theNode->getTrialDisp();
  if (dof < disp.Size() && dof >= 0) {
    result = disp(dof); 
  }  
  
  return result;
}

int 
Domain::setMass(const Matrix &mass, int nodeTag)
{
  Node *theNode = this->getNode(nodeTag);
  if (theNode == 0) {
    return -1;
  }
  return theNode->setMass(mass);  
}

int
Domain::calculateNodalReactions(int flag)
{

  // apply load again! (for case ele load removed and record before an analysis)
  this->applyLoad(committedTime);

  Node *theNode;
  Element *theElement;
  NodeIter &theNodes = this->getNodes();
  while ((theNode = theNodes()) != 0) {
    theNode->resetReactionForce(flag);
  }

  // Ladruno (threaded reactions): same element forces, same serial scatter order.
  if (this->ladrunoThreadedReactions(flag))
    return 0;

  ElementIter &theElements = this->getElements();
  // Ladruno WP-296 (ADR-296): an inactive element (ladrunoActivate off) is out
  // of the model, so it must not reach the reactions either (its body force
  // would). Before WP-296 no interpreter could deactivate an element, so this
  // changes no existing result.
  while ((theElement = theElements()) != 0)
    if (theElement->isSubdomain() == false && theElement->isActive())
      theElement->addResistingForceToNodalReaction(flag);
  return 0;
}

// ---------------------------------------------------------------------------
// Ladruno (threaded reactions) -- the element loop of calculateNodalReactions.
//
// A recorder asking for reactionForce re-runs this every recorded step: one
// resisting-force evaluation per element, about the cost of a residual
// assembly (measured 41 ms of a 103 ms step on 8192 stdBricks). The shape is
// the WP-192 residual loop's (LadrunoThreadedAssembly.cpp): forces of the
// audited elements are computed in parallel into per-element slots, then
// EVERY element is scattered in serial order with Element's base rule, so each
// node receives the same additions in the same order as the serial loop
// (bit-identical). An element that is not audited, or that scatters its own
// way (ladrunoThreadSafeReaction false), runs its serial call in its place.
// Rayleigh forces (flag 2) stay serial: their per-element pool slot is
// allocated by the FE-level audit, which this loop does not run.
// ---------------------------------------------------------------------------
namespace {
struct LadrunoReacCtx {
  Element **e;
  int flag;
  Element *active;
  std::vector<std::vector<double> > *slots;
};
int ladrunoReacBody(int k, void *c)
{
  LadrunoReacCtx *ctx = (LadrunoReacCtx *)c;
  ops_TheActiveElement = ctx->active;   // thread_local (WP-107)
  Element *e = ctx->e[k];
  const Vector &R = (ctx->flag == 0) ? e->getResistingForce()
                                     : e->getResistingForceIncInertia();
  std::vector<double> &slot = (*ctx->slots)[k];
  slot.resize((size_t)R.Size());
  for (int i = 0; i < R.Size(); i++)
    slot[i] = R(i);
  return 0;
}
} // namespace

bool
Domain::ladrunoThreadedReactions(int flag)
{
#ifndef _LADRUNO_OPENMP
  (void)flag;
  return false;
#else
  if (flag != 0 && flag != 1)
    return false;
  const char *why = 0;
  const int nThreads = ladruno_loopThreads(&why);
  if (nThreads <= 1)
    return false;
  if (!ladruno_loopEnabled(LADRUNO_LOOP_RESIDUAL))
    return false;
  if (this->ladrunoThreadedUpdateAllowed() == false)
    return false;
  if (ops_profiler::theProfiler().deep())
    return false;   // H6

  std::vector<Element *> eles;   // H3: snapshot the cursor
  eles.reserve(theElements->getNumComponents());
  {
    ElementIter &theEles = this->getElements();
    Element *e;
    while ((e = theEles()) != 0)
      eles.push_back(e);
  }
  const int nEle = (int)eles.size();
  std::vector<char> safe(nEle, 0);
  int nSafe = 0;
  for (int i = 0; i < nEle; i++)
    if (!eles[i]->isSubdomain() && eles[i]->ladrunoThreadSafeReaction()) {
      safe[i] = 1;
      nSafe++;
    }
  if (nSafe < 2)
    return false;

  {   // H4: the lazy Node trial-state allocation, on one thread
    NodeIter &theNodeIter = this->getNodes();
    Node *nodePtr;
    while ((nodePtr = theNodeIter()) != 0) {
      nodePtr->getTrialDisp();
      nodePtr->getTrialVel();
      nodePtr->getTrialAccel();
    }
  }

  const int C = (nThreads * 64 < 512) ? 512 : nThreads * 64;
  std::vector<std::vector<double> > slots(C);
  Element *active = ops_TheActiveElement;
  Vector piece(48);
  int i = 0;
  while (i < nEle) {
    if (!safe[i]) {
      if (eles[i]->isSubdomain() == false)
        eles[i]->addResistingForceToNodalReaction(flag);
      i++;
      continue;
    }
    int j = i;
    while (j < nEle && safe[j] && j - i < C)
      j++;
    LadrunoReacCtx ctx = { &eles[i], flag, active, &slots };
    ladruno_parallelFor(j - i, nThreads, 4, &ladrunoReacBody, &ctx, 0);
    // the ordered scatter: Element::addResistingForceToNodalReaction's rule
    for (int k = i; k < j; k++) {
      Element *e = eles[k];
      const std::vector<double> &R = slots[k - i];
      const int numNodes = e->getNumExternalNodes();
      Node **theNodes = e->getNodePtrs();
      size_t count = 0;
      for (int n = 0; n < numNodes; n++) {
        Node *theNode = theNodes[n];
        const int ndof = theNode->getNumberDOF();
        piece.resize(ndof);
        for (int d = 0; d < ndof; d++)
          piece(d) = (count < R.size()) ? R[count++] : 0.0;
        theNode->addReactionForce(piece, 1.0);
      }
    }
    i = j;
  }
  ops_TheActiveElement = active;
  return true;
#endif
}

//added by SAJalali
Recorder*
Domain::getRecorder(int tag)
{
	Recorder* res = 0;

	// invoke record on all recorders
	for (int i = 0; i < numRecorders; i++)
	{
		if (theRecorders[i] == 0)
			break;
		if (theRecorders[i]->getTag() == tag)
		{
			res = theRecorders[i];
			break;
		}
	}

	return res;
}




int Domain::activateElements(const ID& elementList)
{
    ElementIter& iter = getElements();
    Element* theElement;
    for (int i = 0; i < elementList.Size(); ++i)
    {
        int eleTag = elementList(i);
        theElement = this->getElement(eleTag);
        if (theElement != 0)
        {
            theElement->activate();
        }
    }
    return 0;
}



int Domain::deactivateElements(const ID& elementList)
{
    // ElementIter& iter = getElements();
    Element* theElement;
    for (int i = 0; i < elementList.Size(); ++i)
    {
        int eleTag = elementList(i);
        theElement = this->getElement(eleTag);
        if (theElement != 0)
        {
            theElement->deactivate();
        }
    }
    return 0;
}
