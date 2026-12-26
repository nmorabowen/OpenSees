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
// $Date: 2009-05-14 22:46:38 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/eigenSOE/ArpackSOE.h,v $

// Written: fmk
// Created: 05/09
//
// Description: This file contains the class definition for ArpackSOE


#ifndef ArpackSOE_h
#define ArpackSOE_h

#include "eigenSOE/EigenSOE.h"
#include <Vector.h>
#include <LadrunoSymmetryGuard.h>   // Ladruno WP-221

class AnalysisModel;
class ArpackSolver;
class LinearSOE;

class ArpackSOE : public EigenSOE
{
  public:
    ArpackSOE(double shift = 0.0);

    ~ArpackSOE();

    int setLinks(AnalysisModel &theModel);
    int setLinearSOE(LinearSOE &theSOE);

    // Ladruno: the SP path wires processID/theChannels through
    // sendSelf/recvSelf when the SOE ships to subdomains; under
    // _PARALLEL_INTERPRETERS nothing ships, so the MP eigen command
    // needs explicit setters (same contract as MumpsParallelSOE's).
    int setProcessID(int processTag);
    int setChannels(int numChannels, Channel **theChannels);

    int getNumEqn(void) const;
    int setSize(Graph &theGraph);
    
    int addA(const Matrix &, const ID &, double fact = 1.0);
    int addM(const Matrix &, const ID &, double fact = 1.0);    
   
    void zeroA(void);
    void zeroM(void);

    double getShift(void);

    // Ladruno #1557: `eigen -noSkipCheck` turns off the search for skipped modes
    void setSkipCheck(bool on) { skipCheck = on; }

    // Ladruno WP-221: ARPACK's path here is symmetric Lanczos (dsaupd), so an
    // unsymmetric K gives wrong modes under ANY `system` storage -- full CSR
    // is no remedy. Every element K of every eigen is checked; the record
    // describes the most recent eigen (`ladrunoSymmetryGuard -eigen`).
    int solve(int numModes, bool generalized, bool findSmallest = true);
    const LadrunoSymmetryGuard &getSymmetryGuard(void) const { return symGuard; }
    
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    friend class ArpackSolver;

	int checkSameInt(int);

  protected:
    
  private:
    double *M;
    int Msize;
    bool mDiagonal;
    double shift;
    AnalysisModel *theModel;
    LinearSOE *theSOE;

    int processID;
    int numChannels;
    Channel **theChannels;
    ID **localCol;
    ID *sizeLocal;

    LadrunoSymmetryGuard symGuard;   // Ladruno WP-221
    int symPass;                     // eigen K assemblies seen by this SOE
    bool inAddM;                     // addM reuses addA for -shift*M
    bool symWarned;                  // warning printed once per SOE

    bool skipCheck;                  // Ladruno #1557
};


#endif



