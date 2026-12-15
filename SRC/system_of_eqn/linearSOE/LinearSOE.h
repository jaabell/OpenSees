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
                                                                        
// $Revision: 1.7 $
// $Date: 2009-08-25 23:18:03 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/linearSOE/LinearSOE.h,v $
                                                                        
                                                                        
#ifndef LinearSOE_h
#define LinearSOE_h

// Written: fmk 
// Created: 11/96
//
// Description: This file contains the class definition for LinearSOE.
// LinearSOE is an abstract base class and thus no objects of it's type
// can be instantiated. It has pure virtual functions which must be
// implemented in it's derived classes. LinearSystemOfEqn is an abstraction 
// of the linear system of equation given by : [A]{X} = {B} - {C},
// where A is a matrix and B,C and X are vectors. To solve the equation means
// given A, B and C to find the unknown X such that the equation is satisfied.
//
// What: "@(#) LinearSOE.h, revA"

#include <MovableObject.h>
#include <OPS_Stream.h>
#include <cstdint>
#include <vector>

class LinearSOESolver;
class Graph;
class Matrix;
class Vector;
class ID;
class AnalysisModel;

class LinearSOE : public MovableObject
{
  public:
    LinearSOE(LinearSOESolver &theSolver, int classTag);    
    LinearSOE(int classTag);    
    virtual ~LinearSOE();

    virtual int solve(void);    
    // Ladruno WP-221: `system ... -strictSymmetry`. ArpackSOE reads it so an
    // eigen refuses an unsymmetric K whatever this system stores.
    virtual int getStrictSymmetry(void) const { return 0; }
    virtual int setLinks(AnalysisModel &theModel);    

    // Ladruno WP-260f2 (Contract #4, ADR-260 §4.5 amendment): incremental NVI
    // wrapper. Migrated subclasses override doSetSize(Graph&), declare setSize
    // final, and return supportsMappedScatter() == true. Un-migrated subclasses
    // keep overriding setSize(Graph&) directly and inherit
    // supportsMappedScatter() == false.
    virtual int setSize(Graph &theGraph);
    virtual int getNumEqn(void) const =0;

    // Ladruno WP-260f2 (Contract #4, R7-1): process-wide monotonic generation
    // assigned on every LinearSOE::setSize() (0 before first setSize).
    uint64_t patternGeneration(void) const { return patternGeneration_; }
    virtual bool supportsMappedScatter(void) const { return false; }
    // Returns 0-based CSR/storage offset into A, -1 if skipped (constrained or
    // half-stored lower triangle), or -2 if an in-bounds entry has no slot.
    virtual int32_t locateEntry(int row, int col) const { return -1; }
    virtual int addAMapped(const double *mColMajor, int nr,
                           const int32_t *map, double fact = 1.0);
    // Destroy-notification hook so LadrunoFastScatter drops cached plans in
    // ~LinearSOE() in addition to the global monotonic generation (R7-1).
    static void registerDestroyHook(void (*hook)(const LinearSOE *));
    
    virtual int addA(const Matrix &, const ID &, double fact = 1.0) =0;
    virtual int addB(const Vector &, const ID &, double fact = 1.0) =0;    
    virtual int setB(const Vector &, double fact = 1.0) =0;        

    virtual int addA(const Matrix &);
    virtual int addColA(const Vector &col, int colIndex, double fact = 1.0);

    virtual void zeroA(void) =0;
    virtual void zeroB(void) =0;

    virtual int formAp(const Vector &p, Vector &Ap);

    virtual const Vector &getX(void) = 0;
    virtual const Vector &getB(void) = 0;    
    virtual const Matrix *getA(void) {return 0;};    
    virtual int saveSparseA(OPS_Stream& output, int baseIndex = 0); 
    virtual int getSparseA(ID& rowIndices, ID& colIndices, Vector& values, int baseIndex = 0);
    virtual int getSparseA(std::vector<int>& rowIndices, std::vector<int>& colIndices, std::vector<double>& values, int baseIndex = 0);
    virtual double getDeterminant(void);
    virtual double normRHS(void) = 0;

    virtual void setX(int loc, double value) =0;
    virtual void setX(const Vector &X) =0;

    // Ladruno: distributed-diagonal hooks for the consistent (Olovsson) mass-scaling
    // parallel PCG. A shared-library integrator (OpenSeesLIB) must drive a cross-rank
    // PCG without referencing the MPI-only MPIDiagonalSOE type, which is linked only
    // into the MP executables. These default to a serial no-op; MPIDiagonalSOE overrides
    // them. isDistributedDiagonal() gates the parallel path; getScalingDiagonalA()
    // returns the factored (1/mass) GLOBAL diagonal; assembleSharedSum() sums a vector's
    // shared-DOF entries across ranks; globalReduceSum() all-reduces a scalar.
    virtual bool isDistributedDiagonal(void) const { return false; }
    virtual const double *getScalingDiagonalA(void) const { return 0; }
    virtual int assembleSharedSum(Vector &v) { return 0; }
    virtual double globalReduceSum(double localVal) const { return localVal; }
    // Ladruno (WP-260b): packed 2-double Allreduce to halve collective latency in
    // consistent-SMS parallel PCG (entry check + per-iteration dot products).
    virtual void globalReduceSum2(double a, double b, double &ga, double &gb) const {
        ga = this->globalReduceSum(a);
        gb = this->globalReduceSum(b);
    }

    LinearSOESolver *getSolver(void);
    
  protected:
    // Ladruno WP-260f2 (Contract #4): subclasses opting into mapped scatter
    // implement doSetSize(Graph&) and keep setSize(Graph&) final.
    virtual int doSetSize(Graph &theGraph);
    int setSolver(LinearSOESolver &newSolver);	        
    AnalysisModel* theModel;
    
  private:
    LinearSOESolver *theSolver;
    uint64_t patternGeneration_;   // Ladruno WP-260f2 (Contract #4 / R7-1)
};


#endif

