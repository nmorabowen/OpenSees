/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 2001, The Regents of the University of California    **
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
                                                                        
// $Revision: 1.3 $
// $Date: 2003-02-14 23:00:42 $
// $Source: /usr/local/cvs/OpenSees/SRC/analysis/algorithm/equiSolnAlgo/LineSearch.h,v $
                                                                        
#ifndef LineSearch_h
#define LineSearch_h

// Written: fmk 
// Created: 11/01

// Description: This file contains the class definition for 
// LineSearch. LineSearch is an abstract base class, 
// i.e. no objects of it's type can be created.  Its subclasses seek
// to find a better solution to R(U)=0 than the solution Ui-1 + delta Ui
// would give, typically Ui = Ui-1 + factor * delta Ui.
// 
// What: "@(#)LineSearch.h, revA"

#include <MovableObject.h>
#include <OPS_Globals.h>

class SolutionAlgorithm;
class IncrementalIntegrator;
class LinearSOE;
class Vector;
//class OPS_Stream; //Jeremic@ucdavis.edu taken out since there is an include<iOPS_Stream.h> in LineSearch.h 

class LineSearch: public MovableObject
{
  public:
    LineSearch(int classTag);
    virtual ~LineSearch();

    // virtual functions
    virtual int newStep(LinearSOE &theSOE) =0;
    // Ladruno (WP-325): dU is the Newton step as the solver returned it, a copy the caller
    // owns. A search must not read it back from theSOE: many integrators write the increment
    // of every update() into X. s0 and s1 are dU^R at eta = 0 and at eta = 1, with the sign
    // of dU^R as the search computes it. On return X is the X found on entry,
    // times eta if eta > 1: the convergence test never reads less than the full step.
    virtual int search(double s0, 
		       double s1, 
		       const Vector &dU,
		       LinearSOE &theSOE, 
		       IncrementalIntegrator &theIntegrator) =0;
    virtual void Print(OPS_Stream &s, int flag =0) =0;
  protected:
    
  private:
};

#endif


