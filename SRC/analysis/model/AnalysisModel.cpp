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
                                                                        
// $Revision: 1.16 $
// $Date: 2009-08-26 00:00:30 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/model/AnalysisModel.cpp,v $
                                                                        
                                                                        
// Written: fmk 
// Created: Fri Sep 20 15:27:47: 1996
// Revision: A
//
// Purpose: This file contains the class definition for AnalysisModel
// AnalysisModel is a container class. The class is responsible for holding
// and providing access to the Elements, Nodes, LoadCases, SP_Constraints 
// and MP_Constraints. These objects are all added to the AnalysisModel by a 
// ModelBuilder.
//
// What: "@(#) AnalysisModel.C, revA"

#include <stdlib.h>

#include <ArrayOfTaggedObjects.h>
#include <AnalysisModel.h>
#include <Domain.h>
#include <FE_Element.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <FE_EleIter.h>
#include <Graph.h>
#include <Vertex.h>
#include <Node.h>
#include <NodeIter.h>
#include <ConstraintHandler.h>


#include <MapOfTaggedObjects.h>
#include <VertexIter.h>       // Ladruno WP-260f2: optional LADRUNO_DUMP_GRAPH audit
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <vector>

#define START_EQN_NUM 0
#define START_VERTEX_NUM 0

namespace {

// Ladruno WP-260f2 (R7-2 / R7-3 / R7-6 / R8-1): ADR-74-aligned dense graph
// construction kill switch and audit hooks, read once at process init.
struct LadrunoBulkGraphConfig {
  bool        enabled;
  bool        forceCollision;
  std::string dumpPrefix;
  LadrunoBulkGraphConfig() {
    const char *e = std::getenv("LADRUNO_BULK_GRAPH");
    enabled = !(e != nullptr && e[0] == '0' && e[1] == '\0');
    const char *fc = std::getenv("LADRUNO_BULK_GRAPH_FORCE_COLLISION");
    forceCollision = (fc != nullptr && fc[0] == '1' && fc[1] == '\0');
    const char *dp = std::getenv("LADRUNO_DUMP_GRAPH");
    if (dp != nullptr && dp[0] != '\0')
      dumpPrefix = dp;
  }
};

LadrunoBulkGraphConfig g_ladrunoBulkGraphCfg;

struct LadrunoStencilDedup {
  struct UniqueEntry {
    std::size_t idOff;
    int         len;
    std::size_t selfOff;
    int         selfCnt;
  };
  std::vector<UniqueEntry> unique;
  std::vector<int>         idPool;
  std::vector<int>         selfPool;
  std::unordered_map<uint64_t, std::vector<int> > buckets;
  bool forceCollision;

  LadrunoStencilDedup(std::size_t reserveCount, bool forceCol)
      : forceCollision(forceCol) {
    buckets.reserve(reserveCount);
    unique.reserve(reserveCount);
  }

  // Matches ONLY on full len + element-wise content compare (R7-3).
  int findOrInsert(const ID &id, int len, int &newIdxOut) {
    uint64_t h = 0x12345678ULL;
    if (!forceCollision) {
      h = 1469598103934665603ULL;
      h ^= static_cast<uint64_t>(static_cast<uint32_t>(len));
      h *= 1099511628211ULL;
      for (int i = 0; i < len; ++i) {
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(id(i)));
        h *= 1099511628211ULL;
      }
    }
    std::vector<int> &b = buckets[h];
    for (std::size_t bi = 0; bi < b.size(); ++bi) {
      const int u = b[bi];
      const UniqueEntry &e = unique[static_cast<std::size_t>(u)];
      if (e.len != len)
        continue;
      const int *cand = &idPool[e.idOff];
      bool same = true;
      for (int k = 0; k < len; ++k) {
        if (cand[k] != id(k)) {
          same = false;
          break;
        }
      }
      if (same)
        return u;
    }
    newIdxOut = static_cast<int>(unique.size());
    UniqueEntry ue;
    ue.idOff   = idPool.size();
    ue.len     = len;
    ue.selfOff = selfPool.size();
    ue.selfCnt = 0;
    for (int k = 0; k < len; ++k)
      idPool.push_back(id(k));
    unique.push_back(ue);
    b.push_back(newIdxOut);
    return -1;
  }
};

// Ladruno WP-305: couple every DOF_Group's own equations in the DOF graph.
//
// Stock getDOFGraph() adds edges from FE_Element IDs only, but the transient
// integrators also assemble each DOF_Group's full ndf x ndf block
// (TransientIntegrator::formTangent -> addA(dofPtr->getTangent(), dofPtr->getID()),
// i.e. nodal mass and Rayleigh alphaM*M). A node that no FE couples across all of
// its free DOFs then has no pattern slot for the off-diagonal entries of that
// block. The common case is a rigidDiaphragm master under `constraints Penalty`
// (or Lagrange): its `fix 0 0 1 1 1 0` DOFs stay equations, tied only to a
// single-DOF PenaltySP_FE, while the PenaltyMP_FE couples DOFs 1, 2 and 6 alone.
// Every sparse SOE then drops the (1,3), (2,4), ... entries — PARDISO and UmfPack
// report it as "DISCARDED" once per SOE; SparseGen, MUMPS etc. drop it silently.
// With a diagonal `mass` the dropped values are exact zeros, so the answer is not
// changed; a node mass with off-diagonal terms would be silently truncated.
//
// Added AFTER the FE edges so the FE-driven adjacency is built exactly as before;
// for a node an element already couples completely, every addEdgeFast below finds
// the edge present (Vertex::addEdge returns 1) and the graph is unchanged. Self
// pairs are skipped (a DOF_Group ID never needs one, and addEdgeFast would count
// it in numEdge). Called from BOTH getDOFGraph paths so the LADRUNO_BULK_GRAPH
// kill switch stays byte-identical to the bulk path.
static void
ladrunoAddDOFGroupCliques(AnalysisModel &model, Graph &g)
{
  DOF_Group *dofPtr = 0;
  DOF_GrpIter &theDOFs = model.getDOFs();
  while ((dofPtr = theDOFs()) != 0) {
    const ID &id = dofPtr->getID();
    const int size = id.Size();
    for (int i = 0; i < size; i++) {
      const int eqn1 = id(i);
      if (eqn1 < START_EQN_NUM)
        continue;
      const int v1 = eqn1 - START_EQN_NUM + START_VERTEX_NUM;
      for (int j = i + 1; j < size; j++) {
        const int eqn2 = id(j);
        if (eqn2 < START_EQN_NUM || eqn2 == eqn1)
          continue;
        g.addEdgeFast(v1, eqn2 - START_EQN_NUM + START_VERTEX_NUM);
      }
    }
  }
}

void
ladrunoDumpGraphAudit(Graph &g, const char *kind, long long selfPairsReplayed)
{
  if (g_ladrunoBulkGraphCfg.dumpPrefix.empty())
    return;
  std::string path = g_ladrunoBulkGraphCfg.dumpPrefix + "_" + kind + ".txt";
  FILE *fp = std::fopen(path.c_str(), "wb");
  if (fp == nullptr)
    return;
  std::fprintf(fp, "numVertex=%d numEdge=%d\n", g.getNumVertex(), g.getNumEdge());
  VertexIter &vi = g.getVertices();
  Vertex *v = nullptr;
  while ((v = vi()) != nullptr) {
    const ID &adj = v->getAdjacency();
    std::fprintf(fp, "V %d ref=%d w=%.17g c=%d deg=%d adj(%d):",
                 v->getTag(), v->getRef(), v->getWeight(),
                 v->getColor(), v->getDegree(), adj.Size());
    for (int k = 0; k < adj.Size(); ++k)
      std::fprintf(fp, " %d", adj(k));
    std::fprintf(fp, "\n");
  }
  std::fclose(fp);

  std::string mpath = g_ladrunoBulkGraphCfg.dumpPrefix + "_" + kind + "_meta.txt";
  FILE *mfp = std::fopen(mpath.c_str(), "wb");
  if (mfp != nullptr) {
    std::fprintf(mfp, "numVertex=%d numEdge=%d selfPairsReplayed=%lld\n",
                 g.getNumVertex(), g.getNumEdge(), selfPairsReplayed);
    std::fclose(mfp);
  }
}

} // namespace

//  AnalysisModel();
//	constructor

AnalysisModel::AnalysisModel(int theClassTag)
:MovableObject(theClassTag),
 myDomain(0), myHandler(0),
 myDOFGraph(0), myGroupGraph(0),
 numFE_Ele(0), numDOF_Grp(0), numEqn(0)
{
    theFEs     = new ArrayOfTaggedObjects(1024);
    theDOFs    =  new ArrayOfTaggedObjects(1024);
    theFEiter  = new FE_EleIter(theFEs);
    theDOFiter = new DOF_GrpIter(theDOFs);

    // for subclasses to use - they provide own container stuff
} 

AnalysisModel::AnalysisModel()
:MovableObject(AnaMODEL_TAGS_AnalysisModel),
 myDomain(0), myHandler(0),
 myDOFGraph(0), myGroupGraph(0),
 numFE_Ele(0), numDOF_Grp(0), numEqn(0)
{
  theFEs     = new ArrayOfTaggedObjects(256);
  theDOFs    = new ArrayOfTaggedObjects(256);
  theFEiter  = new FE_EleIter(theFEs);
  theDOFiter = new DOF_GrpIter(theDOFs);
} 


AnalysisModel::AnalysisModel(TaggedObjectStorage &theFes, TaggedObjectStorage &theDofs)
:MovableObject(AnaMODEL_TAGS_AnalysisModel),
 myDomain(0), myHandler(0),
 myDOFGraph(0), myGroupGraph(0),
 numFE_Ele(0), numDOF_Grp(0), numEqn(0)
{
  theFEs     = &theFes;
  theDOFs    = &theDofs;
  theFEiter  = new FE_EleIter(theFEs);
  theDOFiter = new DOF_GrpIter(theDOFs);
} 


// ~AnalysisModel();    
AnalysisModel::~AnalysisModel()
{
  if (theFEs != 0) {
    theFEs->clearAll();
    delete theFEs;
  }

  if (theDOFs != 0) {
    theDOFs->clearAll();
    delete theDOFs;
  }

  if (theFEiter != 0)
    delete theFEiter;

  if (theDOFiter != 0)
    delete theDOFiter;

  if (myGroupGraph != 0) {
    delete myGroupGraph;    
  }	
  
  if (myDOFGraph != 0) {
    delete myDOFGraph;
  }
}    

void
AnalysisModel::setLinks(Domain &theDomain, ConstraintHandler &theHandler)
{
    myDomain = &theDomain;
    myHandler = &theHandler;
}


// void addFE_Element(FE_Element *);
//	Method to add an element to the model.

bool
AnalysisModel::addFE_Element(FE_Element *theElement)
{
  // check we don't add a null pointer or this is a subclass
  // trying to use this method when it shouldn't
  if (theElement == 0 || theFEs == 0)
      return false;

  // check if an Element with a similar tag already exists in the Domain
  int tag = theElement->getTag();
  TaggedObject *other = theFEs->getComponentPtr(tag);
  if (other != 0) {
    opserr << "AnalysisModel::addFE_Element - element with tag " << tag << "already exists in model\n"; 
    return false;
  }

  // add the element to the container object for the elements
  bool result = theFEs->addComponent(theElement);
  if (result == true) {
    theElement->setAnalysisModel(*this);
    numFE_Ele++;
    return true;  // o.k.
  } else
    return false;


  return result;
}




// void addDOF_Group(DOF_Group *);
//	Method to add an element to the model.

bool
AnalysisModel::addDOF_Group(DOF_Group *theGroup)
{

  // check we don't add a null pointer or this is a subclass trying
  // to use a method it shouldn't be using
  if (theGroup == 0 || theDOFs == 0)
      return false;
  

  // check if an Element with a similar tag already exists in the Domain
  int tag = theGroup->getTag();
  TaggedObject *other = theDOFs->getComponentPtr(tag);
  if (other != 0) {
    opserr << "AnalysisModel::addDOF_Group - group with tag " << tag << "already exists in model\n"; 
    return false;
  }

  // add the element to the container object for the elements
  bool result = theDOFs->addComponent(theGroup);
  if (result == true) {
    numDOF_Grp++;
    return true;  // o.k.
  } else
    return false;
}

void
AnalysisModel::clearAll(void) 
{
    // if the graphs have been constructed delete them
    if (myDOFGraph != 0)
	delete myDOFGraph;

    if (myGroupGraph != 0)
	delete myGroupGraph;    

    theFEs->clearAll();
    theDOFs->clearAll();

    myDOFGraph = 0;
    myGroupGraph = 0;
    
    numFE_Ele =0;
    numDOF_Grp = 0;
    numEqn = 0;    
}

void
AnalysisModel::clearDOFGraph(void) 
{
  if (myDOFGraph != 0)
    delete myDOFGraph;

    myDOFGraph = 0;
}

void
AnalysisModel::clearDOFGroupGraph(void) 
{
  if (myGroupGraph != 0)
    delete myGroupGraph;    
  
  myGroupGraph = 0;
}




int
AnalysisModel::getNumDOF_Groups(void) const
{
  return numDOF_Grp;
}


DOF_Group *
AnalysisModel::getDOF_GroupPtr(int tag)
{
  TaggedObject *other = theDOFs->getComponentPtr(tag);
  if (other == 0) {
    return 0;
  }
  DOF_Group *result = (DOF_Group *)other;
  return result;
}


FE_EleIter &
AnalysisModel::getFEs()
{
    theFEiter->reset();
    return *theFEiter;
}

DOF_GrpIter &
AnalysisModel::getDOFs()
{
    theDOFiter->reset();
    return *theDOFiter;
}

void 
AnalysisModel::setNumEqn(int theNumEqn)
{
    numEqn = theNumEqn;
}

int 
AnalysisModel::getNumEqn(void) const
{
    return numEqn;
}


Graph &
AnalysisModel::getDOFGraph(void)
{
  if (myDOFGraph == 0) {
    // Ladruno WP-260f2 (R7-2 / R7-6 / R8-1): ADR-74-aligned dense ArrayOfTaggedObjects
    // storage + Graph::addEdgeFast + general clique hash-dedup with exact self-pair
    // replay so numEdge, vertex order, degree/weight/color, and adjacency are byte-identical
    // to stock (kill switch: LADRUNO_BULK_GRAPH=0).
    if (!g_ladrunoBulkGraphCfg.enabled) {
      MapOfTaggedObjects *graphStorage = new MapOfTaggedObjects();
      myDOFGraph = new Graph(*graphStorage);

      DOF_Group *dofPtr = 0;
      DOF_GrpIter &theDOFs = this->getDOFs();
      while ((dofPtr = theDOFs()) != 0) {
        const ID &id = dofPtr->getID();
        int size = id.Size();
        for (int i = 0; i < size; i++) {
          int dofTag = id(i);
          if (dofTag >= START_EQN_NUM) {
            Vertex *vertexPtr = myDOFGraph->getVertexPtr(dofTag);
            if (vertexPtr == 0) {
              Vertex *newV = new Vertex(dofTag, dofTag);
              if (newV == 0) {
                opserr << "WARNING AnalysisModel::getDOFGraph - Not Enough Memory to create "
                       << i + 1 << "th Vertex\n";
                return *myDOFGraph;
              }
              if (myDOFGraph->addVertex(newV, false) == false) {
                opserr << "WARNING AnalysisModel::getDOFGraph - error adding vertex\n";
                return *myDOFGraph;
              }
            }
          }
        }
      }

      FE_Element *elePtr = 0;
      FE_EleIter &eleIter = this->getFEs();
      myDOFGraph->startAddEdge();
      while ((elePtr = eleIter()) != 0) {
        const ID &id = elePtr->getID();
        int size = id.Size();
        for (int i = 0; i < size; i++) {
          int eqn1 = id(i);
          if (eqn1 >= START_EQN_NUM) {
            for (int j = i + 1; j < size; j++) {
              int eqn2 = id(j);
              if (eqn2 >= START_EQN_NUM)
                myDOFGraph->addEdgeFast(eqn1 - START_EQN_NUM + START_VERTEX_NUM,
                                        eqn2 - START_EQN_NUM + START_VERTEX_NUM);
            }
          }
        }
      }
      ladrunoAddDOFGroupCliques(*this, *myDOFGraph);   // Ladruno WP-305
      ladrunoDumpGraphAudit(*myDOFGraph, "dof", 0);
      return *myDOFGraph;
    }

    // Pass 1: inspect DOF tag range to choose dense ArrayOfTaggedObjects vs Map fallback.
    int minTag = 0, maxTag = -1, tagSeen = 0;
    {
      DOF_Group *dofPtr = 0;
      DOF_GrpIter &theDOFs = this->getDOFs();
      while ((dofPtr = theDOFs()) != 0) {
        const ID &id = dofPtr->getID();
        int size = id.Size();
        for (int i = 0; i < size; i++) {
          int dofTag = id(i);
          if (dofTag >= START_EQN_NUM) {
            if (tagSeen == 0) {
              minTag = maxTag = dofTag;
            } else {
              if (dofTag < minTag) minTag = dofTag;
              if (dofTag > maxTag) maxTag = dofTag;
            }
            tagSeen++;
          }
        }
      }
    }
    const bool useDense = (tagSeen > 0 && minTag >= 0 &&
                           static_cast<int64_t>(maxTag) < 4 * static_cast<int64_t>(tagSeen) + 1024);
    if (useDense) {
      ArrayOfTaggedObjects *graphStorage = new ArrayOfTaggedObjects(maxTag + 1);
      myDOFGraph = new Graph(*graphStorage);
    } else {
      MapOfTaggedObjects *graphStorage = new MapOfTaggedObjects();
      myDOFGraph = new Graph(*graphStorage);
    }

    // Create a vertex for each free DOF (identical tags, refs, weights, colors).
    {
      DOF_Group *dofPtr = 0;
      DOF_GrpIter &theDOFs = this->getDOFs();
      while ((dofPtr = theDOFs()) != 0) {
        const ID &id = dofPtr->getID();
        int size = id.Size();
        for (int i = 0; i < size; i++) {
          int dofTag = id(i);
          if (dofTag >= START_EQN_NUM) {
            Vertex *vertexPtr = myDOFGraph->getVertexPtr(dofTag);
            if (vertexPtr == 0) {
              Vertex *newV = new Vertex(dofTag, dofTag);
              if (newV == 0) {
                opserr << "WARNING AnalysisModel::getDOFGraph";
                opserr << " - Not Enough Memory to create " << i + 1 << "th Vertex\n";
                return *myDOFGraph;
              }
              if (myDOFGraph->addVertex(newV, false) == false) {
                opserr << "WARNING AnalysisModel::getDOFGraph - error adding vertex\n";
                return *myDOFGraph;
              }
            }
          }
        }
      }
    }

    // Add edges via Graph::addEdgeFast with general stencil hash-consing (R7-3)
    // and exact self-pair replay for repeated equations under Transformation (R8-1).
    FE_Element *elePtr = 0;
    FE_EleIter &eleIter = this->getFEs();
    myDOFGraph->startAddEdge();

    LadrunoStencilDedup dedup(static_cast<std::size_t>(numFE_Ele > 32 ? numFE_Ele / 2 : 32),
                              g_ladrunoBulkGraphCfg.forceCollision);
    long long selfPairsReplayed = 0;

    while ((elePtr = eleIter()) != 0) {
      const ID &id = elePtr->getID();
      int size = id.Size();
      int newIdx = -1;
      int existing = dedup.findOrInsert(id, size, newIdx);
      if (existing >= 0) {
        const LadrunoStencilDedup::UniqueEntry &ue =
            dedup.unique[static_cast<std::size_t>(existing)];
        for (int s = 0; s < ue.selfCnt; ++s) {
          const int v = dedup.selfPool[ue.selfOff + static_cast<std::size_t>(s)];
          myDOFGraph->addEdgeFast(v, v);
          selfPairsReplayed++;
        }
      } else {
        for (int i = 0; i < size; i++) {
          int eqn1 = id(i);
          if (eqn1 >= START_EQN_NUM) {
            const int v1 = eqn1 - START_EQN_NUM + START_VERTEX_NUM;
            for (int j = i + 1; j < size; j++) {
              int eqn2 = id(j);
              if (eqn2 >= START_EQN_NUM) {
                const int v2 = eqn2 - START_EQN_NUM + START_VERTEX_NUM;
                myDOFGraph->addEdgeFast(v1, v2);
                if (v1 == v2) {
                  dedup.selfPool.push_back(v1);
                  dedup.unique[static_cast<std::size_t>(newIdx)].selfCnt++;
                }
              }
            }
          }
        }
      }
    }
    ladrunoAddDOFGroupCliques(*this, *myDOFGraph);   // Ladruno WP-305
    ladrunoDumpGraphAudit(*myDOFGraph, "dof", selfPairsReplayed);
  }

  return *myDOFGraph;
}


Graph &
AnalysisModel::getDOFGroupGraph(void)
{
  if (myGroupGraph == 0) {
    int numVertex = this->getNumDOF_Groups();

    if (numVertex == 0) {
      opserr << "WARNING AnalysisMode::getGroupGraph";
      opserr << "  - 0 vertices, has the Domain been populated?\n";
      exit(-1);
    }

    // Ladruno WP-260f2 (R7-2 / R7-6 / R8-1): kill switch falls back to stock verbatim.
    if (!g_ladrunoBulkGraphCfg.enabled) {
      MapOfTaggedObjects *graphStorage = new MapOfTaggedObjects();
      myGroupGraph = new Graph(*graphStorage);

      DOF_Group *dofPtr;
      DOF_GrpIter &dofIter2 = this->getDOFs();
      int count = START_VERTEX_NUM;
      while ((dofPtr = dofIter2()) != 0) {
        int DOF_GroupTag = dofPtr->getTag();
        int DOF_GroupNodeTag = dofPtr->getNodeTag();
        int numDOF = dofPtr->getNumFreeDOF();
        Vertex *vertexPtr = new Vertex(DOF_GroupTag, DOF_GroupNodeTag, 0, numDOF);
        if (vertexPtr == 0) {
          opserr << "WARNING DOF_GroupGraph::DOF_GroupGraph";
          opserr << " - Not Enough Memory to create ";
          opserr << count << "th Vertex\n";
          return *myGroupGraph;
        }
        myGroupGraph->addVertex(vertexPtr);
      }

      FE_Element *elePtr;
      FE_EleIter &eleIter = this->getFEs();
      while ((elePtr = eleIter()) != 0) {
        const ID &id = elePtr->getDOFtags();
        int size = id.Size();
        for (int i = 0; i < size; i++) {
          int dof1 = id(i);
          for (int j = 0; j < size; j++)
            if (i != j) {
              int dof2 = id(j);
              myGroupGraph->addEdge(dof1, dof2);
            }
        }
      }
      ladrunoDumpGraphAudit(*myGroupGraph, "group", 0);
      return *myGroupGraph;
    }

    // Pass 1: inspect DOF_Group tag range to host on ADR-74 ArrayOfTaggedObjects
    // (O(1) getVertexPtr for serial RCM BFS reads + ascending tag iteration).
    int minTag = 0, maxTag = -1, tagSeen = 0;
    {
      DOF_Group *dofPtr;
      DOF_GrpIter &dofIter1 = this->getDOFs();
      while ((dofPtr = dofIter1()) != 0) {
        int t = dofPtr->getTag();
        if (tagSeen == 0) {
          minTag = maxTag = t;
        } else {
          if (t < minTag) minTag = t;
          if (t > maxTag) maxTag = t;
        }
        tagSeen++;
      }
    }
    const bool useDense = (tagSeen > 0 && minTag >= 0 &&
                           static_cast<int64_t>(maxTag) < 4 * static_cast<int64_t>(tagSeen) + 1024);
    if (useDense) {
      ArrayOfTaggedObjects *graphStorage = new ArrayOfTaggedObjects(maxTag + 1);
      myGroupGraph = new Graph(*graphStorage);
    } else {
      MapOfTaggedObjects *graphStorage = new MapOfTaggedObjects();
      myGroupGraph = new Graph(*graphStorage);
    }

    // Create vertices (identical tag, ref, weight, color).
    {
      DOF_Group *dofPtr;
      DOF_GrpIter &dofIter2 = this->getDOFs();
      int count = START_VERTEX_NUM;
      while ((dofPtr = dofIter2()) != 0) {
        int DOF_GroupTag = dofPtr->getTag();
        int DOF_GroupNodeTag = dofPtr->getNodeTag();
        int numDOF = dofPtr->getNumFreeDOF();
        Vertex *vertexPtr = new Vertex(DOF_GroupTag, DOF_GroupNodeTag, 0, numDOF);
        if (vertexPtr == 0) {
          opserr << "WARNING DOF_GroupGraph::DOF_GroupGraph";
          opserr << " - Not Enough Memory to create ";
          opserr << count << "th Vertex\n";
          return *myGroupGraph;
        }
        myGroupGraph->addVertex(vertexPtr);
      }
    }

    // Add edges via Graph::addEdgeFast (after startAddEdge on dense ascending storage)
    // with general stencil hash-consing (R7-3) and exact R8-1 self-pair replay.
    if (useDense)
      myGroupGraph->startAddEdge();

    auto addGroupEdge = [&](int u, int v) {
      if (useDense && u >= 0 && u <= maxTag && v >= 0 && v <= maxTag)
        myGroupGraph->addEdgeFast(u, v);
      else
        myGroupGraph->addEdge(u, v);
    };

    FE_Element *elePtr;
    FE_EleIter &eleIter = this->getFEs();
    LadrunoStencilDedup dedup(static_cast<std::size_t>(numFE_Ele > 32 ? numFE_Ele / 2 : 32),
                              g_ladrunoBulkGraphCfg.forceCollision);
    long long selfPairsReplayed = 0;

    while ((elePtr = eleIter()) != 0) {
      const ID &id = elePtr->getDOFtags();
      int size = id.Size();
      int newIdx = -1;
      int existing = dedup.findOrInsert(id, size, newIdx);
      if (existing >= 0) {
        const LadrunoStencilDedup::UniqueEntry &ue =
            dedup.unique[static_cast<std::size_t>(existing)];
        for (int s = 0; s < ue.selfCnt; ++s) {
          const int v = dedup.selfPool[ue.selfOff + static_cast<std::size_t>(s)];
          addGroupEdge(v, v);
          selfPairsReplayed++;
        }
      } else {
        for (int i = 0; i < size; i++) {
          int dof1 = id(i);
          for (int j = i + 1; j < size; j++) {
            int dof2 = id(j);
            if (dof1 == dof2) {
              // Stock runs both (i,j) and (j,i) when i != j, incrementing numEdge twice (R8-1).
              addGroupEdge(dof1, dof1);
              addGroupEdge(dof1, dof1);
              dedup.selfPool.push_back(dof1);
              dedup.selfPool.push_back(dof1);
              dedup.unique[static_cast<std::size_t>(newIdx)].selfCnt += 2;
            } else {
              addGroupEdge(dof1, dof2);
            }
          }
        }
      }
    }
    ladrunoDumpGraphAudit(*myGroupGraph, "group", selfPairsReplayed);
  }

  return *myGroupGraph;
}




void 
AnalysisModel::setResponse(const Vector &disp,
			   const Vector &vel, 
			   const Vector &accel)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;

    while ((dofPtr = theDOFGrps()) != 0) {
	dofPtr->setNodeDisp(disp);
	dofPtr->setNodeVel(vel);
	dofPtr->setNodeAccel(accel);	
    }
}	
	
void 
AnalysisModel::setDisp(const Vector &disp)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;

    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->setNodeDisp(disp);
}	
	
void 
AnalysisModel::setVel(const Vector &vel)
{
        DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;
    
    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->setNodeVel(vel);
}	
	

void 
AnalysisModel::setAccel(const Vector &accel)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;
    
    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->setNodeAccel(accel);	
}	

void 
AnalysisModel::incrDisp(const Vector &disp)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;

    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->incrNodeDisp(disp);
}	
	
void 
AnalysisModel::incrVel(const Vector &vel)
{
        DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;
    
    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->incrNodeVel(vel);
}	
	
void 
AnalysisModel::incrAccel(const Vector &accel)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;
    
    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->incrNodeAccel(accel);	
}	


void 
AnalysisModel::setNumEigenvectors(int numEigenvectors)
{
    Node *theNode;
    NodeIter &theNodes = myDomain->getNodes();
    while ((theNode = theNodes()) != 0)
	theNode->setNumEigenvectors(numEigenvectors);
}	

void 
AnalysisModel::setEigenvalues(const Vector &eigenvalues)
{
    myDomain->setEigenvalues(eigenvalues);
}	

const Vector &
AnalysisModel::getEigenvalues(void)
{
  return myDomain->getEigenvalues();
}	



const Vector *
AnalysisModel::getModalDampingFactors(void){
  return myDomain->getModalDampingFactors();
}

bool 
AnalysisModel::inclModalDampingMatrix(void)
{
  return myDomain->inclModalDampingMatrix();
}

void 
AnalysisModel::setEigenvector(int mode, const Vector &eigenvalue)
{
    DOF_GrpIter &theDOFGrps = this->getDOFs();
    DOF_Group 	*dofPtr;
    
    while ((dofPtr = theDOFGrps()) != 0) 
	dofPtr->setEigenvector(mode, eigenvalue);	
}	

void 
AnalysisModel::applyLoadDomain(double pseudoTime)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::applyLoadDomain. No Domain linked.\n";
	return;
    }

    // invoke the method
    myDomain->applyLoad(pseudoTime);
    myHandler->applyLoad();
}


int
AnalysisModel::updateDomain(void)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::updateDomain. No Domain linked.\n";
	return -1;
    }

    // invoke the method
    int res = myDomain->update();
    if (res == 0)
      return myHandler->update();

    return res;
}


int
AnalysisModel::updateDomain(double newTime, double dT)
{

    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::updateDomain. No Domain linked.\n";
	return -1;
    }

    // invoke the method

    int res = 0;
    myDomain->applyLoad(newTime);
    if (res == 0)
      res = myHandler->applyLoad();
    if (res == 0)
      res = myDomain->update();
    if (res == 0)
      res = myHandler->update();

    return res;
}


int
AnalysisModel::analysisStep(double dT)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::newStep. No Domain linked.\n";
	return -1;
    }

    // invoke the method
    return myDomain->analysisStep(dT);
}

int
AnalysisModel::eigenAnalysis(int numMode, bool generalized, bool findSmallest)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::newStep. No Domain linked.\n";
	return -1;
    }

    // invoke the method
    return myDomain->eigenAnalysis(numMode, generalized, findSmallest);
}



int
AnalysisModel::commitDomain(void)
{
    // check to see there is a Domain linked to the Model
    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::commitDomain. No Domain linked.\n";
	return -1;
    }

    // invoke the method
    if (myDomain->commit() < 0) {
	opserr << "WARNING: AnalysisModel::commitDomain - Domain::commit() failed\n";
	return -2;
    }

    return 0;
}

int
AnalysisModel::revertDomainToLastCommit(void)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::revertDomainToLastCommit.";
	opserr << " No Domain linked.\n";
	return -1;
    }

    // invoke the method
    if (myDomain->revertToLastCommit() < 0) {
	opserr << "WARNING: AnalysisModel::revertDomainToLastCommit.";
	opserr << " Domain::revertToLastCommit() failed.\n";
	return -2;
    }	
    return 0;
}

double
AnalysisModel::getCurrentDomainTime(void)
{
    // check to see there is a Domain linked to the Model

    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::getCurrentDomainTime.";
	opserr << " No Domain linked.\n";
	return 0.0;
    }

    // invoke the method
    return myDomain->getCurrentTime();
}


void
AnalysisModel::setCurrentDomainTime(double newTime)
{
    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::getCurrentDomainTime.";
	opserr << " No Domain linked.\n";
    }

    // invoke the method
    myDomain->setCurrentTime(newTime);
}



void
AnalysisModel::setRayleighDampingFactors(double alphaM, double betaK, double betaK0, double betaKc)
{
    if (myDomain == 0) {
	opserr << "WARNING: AnalysisModel::getCurrentDomainTime.";
	opserr << " No Domain linked.\n";
    }

    // invoke the method
    myDomain->setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);
}




Domain *
AnalysisModel::getDomainPtr(void) const
{
    return myDomain;
}


int
AnalysisModel::sendSelf(int cTag, Channel &theChannel)
{
    return 0;
}


int
AnalysisModel::recvSelf(int cTag, Channel &theChannel, 
			FEM_ObjectBroker &theBroker) 
{
    return 0;
}

