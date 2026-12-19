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

// Description: warning for OpenSeesMP runs that combine a parallel system of
// equations (MPIDiagonal, parallel Mumps, PETSc) with a non-parallel numberer.
// The parallel systems treat equal equation numbers on different processes as
// the same (shared) DOF. A Plain/RCM/AMD numberer numbers each process from 0,
// so unrelated DOFs on different processes are summed into one equation and
// the results are wrong without any error. ParallelPlain/ParallelRCM give the
// shared DOFs the same number on every process.

#ifndef ParallelNumberingCheck_h
#define ParallelNumberingCheck_h

#include <classTags.h>
#include <OPS_Globals.h>
#include <DOF_Numberer.h>
#include <LinearSOE.h>

// Prints the warning once per process. np = number of processes.
inline void
OPS_checkParallelNumbering(DOF_Numberer *theNumberer, LinearSOE *theSOE, int np)
{
  static bool warned = false;
  if (warned || np < 2 || theNumberer == 0 || theSOE == 0)
    return;

  int soeTag = theSOE->getClassTag();
  bool parallelSOE = (soeTag == LinSOE_TAGS_MPIDiagonalSOE ||
                      soeTag == LinSOE_TAGS_MumpsParallelSOE ||
                      soeTag == LinSOE_TAGS_PetscSOE);
  if (!parallelSOE || theNumberer->getClassTag() == NUMBERER_TAG_ParallelNumberer)
    return;

  warned = true;
  opserr << "WARNING: this analysis runs on " << np << " processes with a parallel system of equations\n"
         << "  but a non-parallel numberer. Each process numbers its equations from 0, and the\n"
         << "  system sums equal equation numbers across processes, so the results are wrong.\n"
         << "  Use 'numberer ParallelPlain' or 'numberer ParallelRCM'.\n";
}

#endif
