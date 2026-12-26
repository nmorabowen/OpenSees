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

// $Revision: 1.5 $
// $Date: 2010-02-16 18:51:04 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/eigenSOE/ArpackSolver.cpp,v $

// Written: fmk
// Created: 05.09
//
// This is the solver that works on the ArpackSOE. It uses the LinearSOE
// in the SOE to perform the solve() operation if required.
// It uses the ARPACK library to perform the eigenvalue analysis.
// ARPACK is an eigen analysis package which was developed by 
// R.B.Lehoucq, D.C.Sorensen and C.Yang at Rice University. ARPACK is a
// collection of FORTRAN77 subroutines designed to solve large scale eigen
// problems. ARPACK is capable of solving large scale non-Hermitian standard 
// and generalized eigen problems. When the matrix <B>K</B> is symmetric, 
// the method is a variant of the Lanczos process called Implicitly Restarted
// Lanczos Method (IRLM).

//
// It is based on previous work of Jun Peng(Stanford)
//

#include <DataFileStream.h>
#include <ArpackSolver.h>
#include <ArpackSOE.h>
#include <LinearSOE.h>

#include <math.h>
#include <f2c.h>

#include <stdio.h>
#include <AnalysisModel.h>
#include <DOF_GrpIter.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <FE_Element.h>
#include <Integrator.h>
#include <string.h>
#include <Channel.h>

#include <algorithm>   // Ladruno #1557
#include <vector>
#include <fstream>
#include <iostream>
using namespace std;

static double *workArea = 0;
static int sizeWork = 0;

ArpackSolver::ArpackSolver()
:EigenSolver(EigenSOLVER_TAGS_ArpackSolver),
 theSOE(0), theArpackSOE(0), numModesMax(0), numMode(0), size(0),
 eigenvalues(0), eigenvectors(0), 
 v(0), workl(0), workd(0), resid(0), select(0),
 sizeMax(0), ncvMax(0)
{
  // do nothing here.    
}


ArpackSolver::~ArpackSolver()
{
  if (eigenvalues != 0)
    delete [] eigenvalues;
  if (eigenvectors !=0)
    delete [] eigenvectors;
  if (v != 0)
    delete [] v;
  if (workl != 0)
    delete [] workl;
  if (workd != 0)
    delete [] workd;
  if (resid != 0)
    delete [] resid;
  if (select != 0)
    delete [] select;
  if (workArea != 0)
    delete [] workArea;
  workArea = 0;
  sizeWork = 0;
}

#ifdef _WIN32

extern "C" int  DSAUPD(int *ido, char* bmat, 
		       int *n, char *which,
		       int *nev, 
		       double *tol, double *resid, int *ncv, double *v, 
		       int *ldv,
		       int *iparam, int *ipntr, double *workd, double *workl,
		       int *lworkl, int *info);

extern "C" int  DSEUPD(bool *rvec, char *howmny,
		       logical *select, double *d, double *z,
		       int *ldz, double *sigma, char *bmat,
		       int 	*n, char *which,
		       int *nev, double *tol, double *resid, int *ncv, 
		       double *v,
		       int *ldv, int *iparam, int *ipntr, double *workd, 
		       double *workl, int *lworkl, int *info);

extern "C" int  DSTEQR(char *compz, int *n, double *d, double *e, double *z,
		       int *ldz, double *work, int *info);   // Ladruno #1557
#else

extern "C" int dsteqr_(char *compz, int *n, double *d, double *e, double *z,
		       int *ldz, double *work, int *info);   // Ladruno #1557

extern "C" int dsaupd_(int *ido, char* bmat, int *n, char *which, int *nev, 
		       double *tol, double *resid, int *ncv, double *v, int *ldv,
		       int *iparam, int *ipntr, double *workd, double *workl,
		       int *lworkl, int *info);

extern "C" int dseupd_(bool *rvec, char *howmny, logical *select, double *d, double *z,
		       int *ldz, double *sigma, char *bmat, int *n, char *which,
		       int *nev, double *tol, double *resid, int *ncv, double *v,
		       int *ldv, int *iparam, int *ipntr, double *workd, 
		       double *workl, int *lworkl, int *info);
#endif




// Ladruno #1555: (re)allocate the work arrays when any of the three sizes has
// grown or the number of equations has changed. Upstream looked at numModes
// only, so an eigen repeated on a model that had gained equations overran them.
void
ArpackSolver::setWorkSpace(int n, int nev, int ncv)
{
  if (n == sizeMax && nev <= numModesMax && ncv <= ncvMax)
    return;

  if (n == sizeMax) {
    if (nev < numModesMax) nev = numModesMax;
    if (ncv < ncvMax) ncv = ncvMax;
  }

  if (v != 0) delete [] v;
  if (workl != 0) delete [] workl;
  if (workd != 0) delete [] workd;
  if (eigenvalues != 0) delete [] eigenvalues;
  if (eigenvectors != 0) delete [] eigenvectors;
  if (resid != 0) delete [] resid;
  if (select != 0) delete [] select;

  size_t nn = n;
  v = new double[nn * ncv]();
  workl = new double[ncv*ncv + 8*ncv + 1]();
  workd = new double[3 * nn + 1]();
  eigenvalues = new double[nev]();
  eigenvectors = new double[nn * nev]();
  resid = new double[nn]();
  select = new int[ncv]();

  sizeMax = n;
  numModesMax = nev;
  ncvMax = ncv;
}

int
ArpackSolver::solve(int numModes, bool generalized, bool findSmallest)
{
  if (generalized == false) {
    opserr << "ArpackSolver::solve() - at moment only solves generalized problem\n";
    return -1;
  }

  // Ladruno #1555: no mode is readable until this solve has all of them
  numMode = 0;

  theSOE = theArpackSOE->theSOE;

  if (theSOE == 0) {
    opserr << "ArpackSolver::setSize() - no LinearSOE set\n";
    return -1;
  }
  
  int n = size;
  int nev = numModes;
  int ncv = getNCV(n, nev);
  int ldv = n;
  int lworkl = ncv*ncv + 8*ncv;

  int processID = theArpackSOE->processID;
  
  char which[3];
  if (findSmallest == true) {
    strcpy(which, "LM");
  }  else {
    strcpy(which, "SM");
  }


  char bmat = 'G';
  char howmy = 'A';
  
  // some more variables
  double tol = 0.0;
  int info = 0;
  int maxitr = 1000;
  int mode = 3;
  
  iparam[0] = 1;
  iparam[2] = maxitr;
  iparam[6] = mode; 

  
  bool rvec = true;
  
  int ido = 0;
  int ierr = 0;
  
  // Ladruno #1555: ARPACK can return with fewer converged modes than requested
  // (iparam[4] < nev, info 1 or 3). Upstream printed a line and returned success
  // with leftover memory in the missing slots. Now the solve is repeated and, if
  // modes are still missing, fails.
  //  - Usual reason: a repeated eigenvalue with tol = 0 (machine precision). The
  //    second copy that rounding brings into a small Krylov space holds the
  //    first one's error bound at 2-4 eps, for ever.
  //  - A retry starts from a new vector (dgetv0 continues its random sequence)
  //    in a larger space, where this stall is rare. Do not loosen tol instead:
  //    that makes ARPACK skip copies of a repeated mode much more often.
  //  - No size is safe from skipping a mode, neither here nor in the first
  //    attempt: addSkippedModes (#1557) looks for skipped modes after both.
  //  - The space cannot exceed the rank of M. dsaupd then returns -9999 with the
  //    size it could build in iparam[4]: the next attempt uses that size.
  //  - The restarts are scaled so each attempt costs about the same.
  //  - The first attempt is unchanged, and so is its result.
  const int maxAttempts = 4;
  const int ncvFirst = ncv;
  int ncvLimit = n;

  for (int attempt = 1; ; attempt++) {

  setWorkSpace(n, nev, ncv);
  lworkl = ncv*ncv + 8*ncv;
  tol = 0.0;
  info = 0;
  ido = 0;
  iparam[0] = 1;
  iparam[2] = maxitr;
  iparam[6] = mode;
  if (attempt > 1 && ncv > ncvFirst) {
    iparam[2] = int(double(maxitr)*(ncvFirst - nev)/(ncv - nev));
    if (iparam[2] < 20)
      iparam[2] = 20;
  }

  while (1) { 
      

#ifdef _WIN32
    unsigned int sizeWhich =2;
    unsigned int sizeBmat =1;
    unsigned int sizeHowmany =1;
    unsigned int sizeOne = 1;

   // opserr << "ArpackSOE::solver) -  before DSAPPD\n";
    DSAUPD(&ido, &bmat, &n, which, &nev, &tol, resid, 
	   &ncv, v, &ldv,
	   iparam, ipntr, workd, workl, &lworkl, &info);
	// opserr << "ArpackSOE::solver) - 1 after DSAPPD\n";
#else
    dsaupd_(&ido, &bmat, &n, which, &nev, &tol, resid, &ncv, v, &ldv,
	    iparam, ipntr, workd, workl, &lworkl, &info);
#endif
	

	if (theArpackSOE->checkSameInt(ido) != 1) {
		opserr << "ArpackSolver::solve - ido values not the same .. ido, processID: "
			<< ido << " " << processID << endln;
		return -1;
	}

    if (ido == -1) {
    
      myMv(n, &workd[ipntr[0]-1], &workd[ipntr[1]-1]); 
    
      theVector.setData(&workd[ipntr[1] - 1], size);
     
      if (processID > 0)
	theSOE->zeroB();
      else
	theSOE->setB(theVector);

      ierr = theSOE->solve();
      // Ladruno WP-221: a failed linear solve used to be IGNORED here (ierr
      // was stored and never read), so ARPACK iterated on whatever X held
      // and `eigen` could return 0 with modes of a system that was never
      // solved. Stop instead: this is also what lets `system Pardiso
      // -strictSymmetry` (and ProfileSPD's) fail an eigen whose stiffness is
      // unsymmetric. Serial semantics: a rank-local failure is not made
      // collective here.
      if (ierr < 0) {
	opserr << "ArpackSolver::solve() - the LinearSOE failed to solve "
	          "(returned " << ierr << "); eigen aborted\n";
	return -1;
      }
      const Vector &X = theSOE->getX();
      theVector = X;
      
      continue;
      
    } else if (ido == 1) {
      
      //  double ratio = 1.0;
      myCopy(n, &workd[ipntr[2]-1], &workd[ipntr[1]-1]);
      //opserr << "ArpackSOE::solver) - 1 before SOE-setVector\n"; 
      theVector.setData(&workd[ipntr[1] - 1], size);
	   //opserr << "ArpackSOE::solver) - 1 after SOE-setEVctor\n";
      if (processID > 0)
	     theSOE->zeroB();
      else
	      theSOE->setB(theVector);

      ierr = theSOE->solve();   // Ladruno WP-221: checked, as above
      if (ierr < 0) {
	opserr << "ArpackSolver::solve() - the LinearSOE failed to solve "
	          "(returned " << ierr << "); eigen aborted\n";
	return -1;
      }
   
      const Vector &X = theSOE->getX();
      theVector = X;
      //      theVector.setData(&workd[ipntr[1] - 1], size);

      continue;
      
    } else if (ido == 2) {     

      myMv(n, &workd[ipntr[0]-1], &workd[ipntr[1]-1]);

      continue;
    }
    break;
  }

  // Ladruno #1555: in parallel every rank must take the same decision here, or
  // the ones that go on wait for the others for ever. Both calls are collective
  // and give all ranks the same answer.
  int sameInfo = theArpackSOE->checkSameInt(info);
  int sameConv = theArpackSOE->checkSameInt(iparam[4]);
  if (sameInfo != 1 || sameConv != 1) {
    opserr << "ArpackSolver::solve() - the processes do not agree on the "
              "converged modes; eigen failed. processID, info, converged: "
           << processID << " " << info << " " << iparam[4] << endln;
    return -1;
  }

  int numConverged = (info < 0) ? 0 : iparam[4];

  if (numConverged >= nev || (info < 0 && attempt == 1))
    break;

  if (attempt == maxAttempts) {
    if (processID <= 0)
      opserr << "ArpackSolver::solve() - " << numConverged << " of the "
             << nev << " requested modes converged after " << attempt
             << " attempts (ARPACK info " << info << "); eigen failed and "
                "returns no modes. Try fewer modes, -fullGenLapack (small "
                "models) or -feast.\n";
    return -5;
  }

  if (info == -9999 && iparam[4] > nev && iparam[4] < ncvLimit)
    ncvLimit = iparam[4];
  int ncvLast = ncv;
  ncv = (attempt + 1)*ncvFirst;
  if (ncv > ncvLimit)
    ncv = ncvLimit;

  if (processID <= 0)
    opserr << "ArpackSolver::solve() - " << numConverged << " of " << nev
           << " modes converged with " << ncvLast << " Lanczos vectors (ARPACK "
              "info " << info << "); trying again with " << ncv << endln;

  } // next attempt
  
  if (info < 0) {
    opserr << "ArpackSolver::Error with _saupd info = " << info << endln;
    switch(info) {
      
    case -1: 
      opserr << "N must be positive.\n";
      break;
    case -2: 
      opserr << "NEV must be positive.\n";
      break;
    case -3: 
      opserr << "NCV must be greater than NEV and less than or equal to N.\n";
      break;
    case -4:
      opserr << "The maximum number of Arnoldi update iterations allowed\n";
      break;
    case -5: 
      opserr << "WHICH must be one of 'LM', 'SM', 'LA', 'SA' or 'BE'.\n";
      break;
    case -6: 
      opserr << "BMAT must be one of 'I' or 'G'.\n";
      break;
    case -7: 
      opserr << "Length of private work array WORKL is not sufficient.\n";
      break;
    case -8: 
      opserr << "Error return from trid. eigenvalue calculation\n";
      opserr << "Informatinal error from LAPACK routine dsteqr.\n";
      break;
    case -9: 
      opserr << "Starting vector is zero.\n";
      break;
    case -10: 
      opserr << "IPARAM(7) must be 1,2,3,4,5.\n";
      break;
    case -11: 
      opserr << "IPARAM(7) = 1 and BMAT = 'G' are incompatible.\n";
      break;
    case -12: 
      opserr << "IPARAM(1) must be equal to 0 or 1.\n";
      break;
    case -13:
      opserr << "NEV and WHICH = 'BE' are incompatible.\n";
      break;
    case -9999:
      opserr << "Could not build an Arnoldi factorization.\n";
      opserr << "IPARAM(5) - the size of the current Arnoldi factorization is " << iparam[4] << ".\n";
      opserr << "The user is advised to check that enough workspace and array storage have been allocated.\n";
      break;
    default:
      opserr << "unrecognised return value\n";
    }

    // Ladruno #1555: the arrays stay allocated (they were deleted here, but
    // numModesMax was not reset, so the next eigen used null pointers)
    return info;
  } else {
    double sigma = shift;
    if (iparam[4] > 0) {
      rvec = true;
      n = size;    
      ldv = n;
      
#ifdef _WIN32
      unsigned int sizeWhich =2;
      unsigned int sizeBmat =1;
      unsigned int sizeHowmany =1;
      
      DSEUPD(&rvec, &howmy, (logical*)(select), eigenvalues, eigenvectors, &ldv, &sigma, &bmat, &n, which,
	     &nev, &tol, resid, &ncv, v, &ldv, iparam, ipntr, workd,
	     workl, &lworkl, &info);
#else
      dseupd_(&rvec, &howmy, (logical*)(select), eigenvalues, eigenvectors, &ldv, &sigma, &bmat, &n, which,
	      &nev, &tol, resid, &ncv, v, &ldv, iparam, ipntr, workd,
	      workl, &lworkl, &info);
#endif
      if (info != 0) {
	opserr << "ArpackSolver::Error with dseupd_" << info;
	switch(info) {
	  
	case -1: 
	  opserr << " N must be positive.\n";
	  break;
	case -2: 
	  opserr << " NEV must be positive.\n";
	  break;
	case -3: 
	  opserr << " NCV must be greater than NEV and less than or equal to N.\n";
	  break;
	case -5: 
	  opserr << " WHICH must be one of 'LM', 'SM', 'LA', 'SA' or 'BE'.\n";
	  break;
	case -6: 
	  opserr << " BMAT must be one of 'I' or 'G'.\n";
	  break;
	case -7: 
	  opserr << " Length of private work WORKL array is not sufficient.\n";
	  break;
	case -8: 
	  opserr << " Error return from trid. eigenvalue calculation";
	  opserr << "Information error from LAPACK routine dsteqr.\n";
	  break;
	case -9: 
	  opserr << " Starting vector is zero.\n";
	  break;
	case -10: 
	  opserr << " IPARAM(7) must be 1,2,3,4,5.\n";
	  break;
	case -11: 
	  opserr << " IPARAM(7) = 1 and BMAT = 'G' are incompatibl\n";
	  break;
	case -12: 
	  opserr << " NEV and WHICH = 'BE' are incompatible.\n";
	  break;
	case -14: 
	  opserr << " DSAUPD did not find any eigenvalues to sufficient accuracy.\n";
	  break;
	case -15: 
	  opserr << " HOWMNY must be one of 'A' or 'S' if RVEC = .true.\n";
	  break;
	case -16: 
	  opserr << " HOWMNY = 'S' not yet implemented\n";
	  break;
	default:
	  ;
	}
	
	
	// Ladruno #1555: a positive info was taken as success by the callers
	return (info > 0) ? -info : info;
	
      }
    }
  }
  
  // Ladruno #1557: convergence does not mean that no mode was skipped. Not for
  // -findLargest: a skipped mode is then at the far end of the spectrum of the
  // operator, where a short Lanczos run finds nothing.
  if (theArpackSOE->skipCheck && findSmallest) {
    int res = this->addSkippedModes(numModes);
    if (res < 0)
      return res;
  }

  numMode = numModes;

  /*
  ofstream outfile;
  outfile.open("eigenvectors.dat", ios::out);
  for (int i=0; i<n; i++) {
    for (int j=0; j<numMode; j++) {
      //  int index = (mode - 1) * size;
      //  theVector.setData(&eigenvectors[index], size);
      outfile << eigenvectors[j*n + i] << " ";
    }
    outfile << "\n";
  }
  outfile.close();

  bool mDiagonal = theArpackSOE->mDiagonal;
  if (mDiagonal == true) {
    outfile.open("mass.dat", ios::out);
    int Msize = theArpackSOE->Msize;
    double *M = theArpackSOE->M;
    if (n <= Msize) {
      for (int i=0; i<n; i++)
	outfile << M[i] << " ";
    }
    outfile.close();
  }
  */

  // clean up the memory
  return 0;
}


// Ladruno #1557: result = (K - shift*M)^-1 Mx, with the calls of the loop above
int
ArpackSolver::applyOperator(double *Mx, double *result)
{
  Vector rhs(Mx, size);
  if (theArpackSOE->processID > 0)
    theSOE->zeroB();
  else
    theSOE->setB(rhs);

  int ierr = theSOE->solve();
  if (ierr < 0) {
    opserr << "ArpackSolver::solve() - the LinearSOE failed to solve "
              "(returned " << ierr << "); eigen aborted\n";
    return -1;
  }
  const Vector &X = theSOE->getX();
  for (int i=0; i<size; i++)
    result[i] = X(i);
  return 0;
}


// Ladruno #1557: ARPACK can report full convergence and still have skipped a
// copy of a repeated (or nearly repeated) mode, with the next higher mode in its
// place. One start vector holds one direction of a repeated eigenvalue; the
// other copies enter the Krylov space through rounding only, and the solve can
// end before they do. A larger space makes it rarer on some models and not on
// others.
//
// So look at what is left: in the space M-orthogonal to the modes found, a
// skipped mode is the dominant one, and a short Lanczos run meets it at once.
// Put it in the place of the highest mode and look again, until nothing lower is
// left. Each round adds a mode that belongs to the answer, so nev rounds are
// enough; more means that the modes cannot be told apart, and eigen fails.
//
// This is a search, not a proof: a mode that the start vector has no component
// of stays unseen. The start vector is our own and always the same, so ARPACK's
// random sequence, and with it the result of the next eigen, does not change.
//
// Returns 0, or < 0 if the modes could not be checked or completed.
int
ArpackSolver::addSkippedModes(int nev)
{
  const int n = size;
  const int processID = theArpackSOE->processID;
  std::vector<double> mode(n);

  for (int round = 0; ; round++) {

    // the found mode that is farthest from the shift would have to give way
    int last = 0;
    for (int i=1; i<nev; i++)
      if (fabs(eigenvalues[i] - shift) > fabs(eigenvalues[last] - shift))
	last = i;
    const double thetaLast = 1.0/fabs(eigenvalues[last] - shift);

    double theta = 0.0;
    int found = this->findSkippedMode(nev, round, thetaLast, theta, &mode[0]);
    if (found < 0)
      return found;
    if (found == 0) {
      if (round > 0 && processID <= 0)
	opserr << "ArpackSolver::solve() - ARPACK had skipped " << round
	       << " of the " << nev << " modes (repeated or close modes); "
	          "found and added\n";
      return 0;
    }
    if (round == nev) {
      if (processID <= 0)
	opserr << "ArpackSolver::solve() - lower modes than the " << nev
	       << " found keep appearing after " << round << " were added; "
	          "eigen failed and returns no modes. Try -fullGenLapack "
	          "(small models) or -feast.\n";
      return -6;
    }

    // out with the last one, in with the new one, in ascending order
    const double lambda = shift + 1.0/theta;
    int pos = last;
    for ( ; pos < nev-1; pos++) {
      eigenvalues[pos] = eigenvalues[pos+1];
      memcpy(&eigenvectors[size_t(pos)*n], &eigenvectors[size_t(pos+1)*n],
	     n*sizeof(double));
    }
    for ( ; pos > 0 && eigenvalues[pos-1] > lambda; pos--) {
      eigenvalues[pos] = eigenvalues[pos-1];
      memcpy(&eigenvectors[size_t(pos)*n], &eigenvectors[size_t(pos-1)*n],
	     n*sizeof(double));
    }
    eigenvalues[pos] = lambda;
    memcpy(&eigenvectors[size_t(pos)*n], &mode[0], n*sizeof(double));
  }
}


// Ladruno #1557: Lanczos with full reorthogonalization for the dominant
// eigenpair of (K - shift*M)^-1 M in the complement of the nev modes found.
// Returns 1 with the pair if it is closer to the shift than thetaLast, 0 if
// there is none, < 0 on failure. Every rank does the same operations on the same
// numbers; the decision of each step is compared all the same.
int
ArpackSolver::findSkippedMode(int nev, int round, double thetaLast,
			      double &theta, double *mode)
{
  const int n = size;
  const int minSteps = 8;      // before "there is none" is believed
  const int maxSteps = 200;
  const double margin = 1.0e-8;   // relative; a copy of the last mode is a tie

  std::vector<std::vector<double> > Q;       // the Lanczos vectors
  std::vector<double> alpha, beta;           // the tridiagonal matrix
  std::vector<double> w(n), Mw(n), z, work;

  // w <- w minus its components along the modes found and Q. Twice, for full
  // orthogonality; Mw is up to date on return, and so is the M-norm.
  auto orthogonalize = [&](double *lastCoef) -> double {
    for (int pass=0; pass<2; pass++) {
      this->myMv(n, &w[0], &Mw[0]);
      const int numQ = (int)Q.size();
      for (int j=0; j<nev+numQ; j++) {
	const double *q = (j < nev) ? &eigenvectors[size_t(j)*n] : &Q[j-nev][0];
	double c = 0.0;
	for (int i=0; i<n; i++)
	  c += q[i]*Mw[i];
	for (int i=0; i<n; i++)
	  w[i] -= c*q[i];
	if (lastCoef != 0 && j == nev+numQ-1)
	  *lastCoef += c;
      }
    }
    this->myMv(n, &w[0], &Mw[0]);
    double norm = 0.0;
    for (int i=0; i<n; i++)
      norm += w[i]*Mw[i];
    return sqrt(fabs(norm));
  };

  // the start vector: random, the same on every rank and in every call
  unsigned long long seed = 88172645463325252ULL + 7919ULL*round;
  for (int i=0; i<n; i++) {
    seed ^= seed << 13;  seed ^= seed >> 7;  seed ^= seed << 17;
    w[i] = double(seed >> 11)/4503599627370496.0 - 1.0;
  }
  this->myMv(n, &w[0], &Mw[0]);
  double norm0 = 0.0;
  for (int i=0; i<n; i++)
    norm0 += w[i]*Mw[i];
  norm0 = sqrt(fabs(norm0));
  double norm = orthogonalize(0);

  // decisions: 0 go on, 1 found, 2 there is none, 3 failed
  int decision = 0;
  if (!(norm > 1.0e-11*norm0))
    decision = 2;              // the modes found are all that M has
  if (norm != norm || norm0 != norm0)
    decision = 3;
  if (theArpackSOE->checkSameInt(decision) != 1)
    decision = 3;

  if (decision == 0) {
    // one application, so that the first vector is in the range of the operator
    for (int i=0; i<n; i++)
      Mw[i] /= norm;
    if (this->applyOperator(&Mw[0], &w[0]) < 0)
      return -1;
    norm = orthogonalize(0);
    if (!(norm > 1.0e-14*thetaLast))
      decision = 2;
    if (norm != norm)
      decision = 3;
    if (theArpackSOE->checkSameInt(decision) != 1)
      decision = 3;
  }

  while (decision == 0) {

    // the next Lanczos vector; Mw goes with it
    for (int i=0; i<n; i++) {
      w[i] /= norm;
      Mw[i] /= norm;
    }
    Q.push_back(w);
    if (this->applyOperator(&Mw[0], &w[0]) < 0)
      return -1;
    double a = 0.0;
    norm = orthogonalize(&a);
    alpha.push_back(a);
    beta.push_back(norm);

    // the dominant Ritz pair and its error bound
    int m = (int)alpha.size();
    std::vector<double> d(alpha), e(beta);
    z.assign(size_t(m)*m, 0.0);
    work.assign(2*m, 0.0);
    char compz = 'I';
    int info = 0;
#ifdef _WIN32
    DSTEQR(&compz, &m, &d[0], &e[0], &z[0], &m, &work[0], &info);
#else
    dsteqr_(&compz, &m, &d[0], &e[0], &z[0], &m, &work[0], &info);
#endif
    int top = (fabs(d[0]) > fabs(d[m-1])) ? 0 : m-1;
    theta = d[top];
    const double *s = &z[size_t(top)*m];
    const double value = fabs(theta);
    const double bound = norm*fabs(s[m-1]);

    if (info != 0 || value != value || bound != bound)
      decision = 3;
    else if (value > thetaLast*(1.0 + margin)) {
      // a Ritz value never exceeds the largest eigenvalue: a mode was skipped.
      // Go on to machine precision, like ARPACK
      if (bound <= 1.0e-15*value)
	decision = 1;
    } else if (bound <= 1.0e-4*value || value + 10.0*bound < thetaLast) {
      if (m >= minSteps || norm <= 1.0e-13*value)
	decision = 2;
    }
    if (decision == 0 && m >= maxSteps)
      decision = 3;
    if (theArpackSOE->checkSameInt(decision) != 1)
      decision = 3;

    if (decision == 1) {
      std::fill(w.begin(), w.end(), 0.0);
      for (int j=0; j<m; j++)
	for (int i=0; i<n; i++)
	  w[i] += s[j]*Q[j][i];
      Q.clear();
      norm = orthogonalize(0);
      for (int i=0; i<n; i++)
	mode[i] = w[i]/norm;
    }
  }

  if (decision == 3) {
    if (theArpackSOE->processID <= 0)
      opserr << "ArpackSolver::solve() - the search for skipped modes failed "
	        "after " << (int)alpha.size() << " steps; eigen failed and returns "
	        "no modes. -noSkipCheck leaves the search out.\n";
    return -7;
  }
  return (decision == 1) ? 1 : 0;
}


int 
ArpackSolver::getNCV(int n, int nev)
{
  int result;
  if (2*nev > nev+8) {
    result = nev+8;
  } else {
    result = 2*nev;
  }
  
  if (result >= n) {
    result = n;
  }
  
  return result;
}


void
ArpackSolver::myMv(int n, double *v, double *result)
{
  Vector x(v, n);
  Vector y(result,n);
    
  bool mDiagonal = theArpackSOE->mDiagonal;

  if (mDiagonal == true) {

    int Msize = theArpackSOE->Msize;
    double *M = theArpackSOE->M;

    /* for output
    DataFileStream dataStream("M.txt");
    dataStream.open();
    for (int i=0; i<n; i++)
      dataStream << M[i] << endln;
    dataStream.close();
    */

    if (n <= Msize) {
      for (int i=0; i<n; i++)
	result[i] = M[i]*v[i];
    } else {
      opserr << "ArpackSolver::myMv() n > Msize!\n";
      return;
    }

  } else {

    y.Zero();

    AnalysisModel *theAnalysisModel = theArpackSOE->theModel;
    
    // loop over the FE_Elements
    FE_Element *elePtr;
    FE_EleIter &theEles = theAnalysisModel->getFEs();    
    while((elePtr = theEles()) != 0) {
      const Vector &b = elePtr->getM_Force(x, 1.0);
      y.Assemble(b, elePtr->getID(), 1.0);
    }

    // loop over the DOF_Groups
    DOF_Group *dofPtr;
    DOF_GrpIter &theDofs = theAnalysisModel->getDOFs();
    while ((dofPtr = theDofs()) != 0) {
      const Vector &a = dofPtr->getM_Force(x,1.0);      
      y.Assemble(a, dofPtr->getID(), 1.0);
    }
  }

  // if paallel we have to merge the results
  int processID = theArpackSOE->processID;
  if (processID != -1) {
    Channel **theChannels = theArpackSOE->theChannels;
    int numChannels = theArpackSOE->numChannels;
    if (processID != 0) {
      theChannels[0]->sendVector(0, 0, y);
      theChannels[0]->recvVector(0, 0, y);
    } else {
      Vector other(workArea, n);
      // recv contribution from remote & add
      for (int i=0; i<numChannels; i++) {
	theChannels[i]->recvVector(0,0,other);
	y += other;
      }
      // send result back
      for (int i=0; i<numChannels; i++) {
	theChannels[i]->sendVector(0,0,y);
      }
    }
  }
}
    
void
ArpackSolver::myCopy(int n, double *v, double *result)
{
  for (int i=0; i<n; i++) {
    result[i] = v[i];
  }
}


int
ArpackSolver::setEigenSOE(ArpackSOE &theArpSOE)
{
  theArpackSOE = &theArpSOE;
  shift = theArpackSOE->getShift();
  return 0;
}


const Vector &
ArpackSolver::getEigenvector(int mode)
{
  if (mode <= 0 || mode > numMode) {
    // Ladruno #1555: a zero vector, not a pointer outside eigenvectors
    static Vector noVector;
    noVector.resize(size);
    noVector.Zero();
    return noVector;
  }
  
  int index = (mode - 1) * size;
  
  theVector.setData(&eigenvectors[index], size);


  

  return theVector;;  
}


double
ArpackSolver::getEigenvalue(int mode)
{
  if (mode <= 0 || mode > numMode) {
    opserr << "ArpackSOE::getEigenvalue() - mode is out of range(1 - nev)";
    return -1;
  }
  
  if (eigenvalues != 0)
    return eigenvalues[mode-1];
  else {
    opserr << "ArpackSOE::getEigenvalue() - eigenvalues not yet determined";
    return -2;
  }      
}


int
ArpackSolver::setSize()
{
  size = theArpackSOE->Msize;

  if (sizeWork < size)
    if (workArea != 0)
      delete [] workArea;

  workArea = new double[size];
  
  return 0;
}


int    
ArpackSolver::sendSelf(int commitTag, Channel &theChannel)
{
    return 0;
}

int
ArpackSolver::recvSelf(int commitTag, Channel &theChannel, 
		       FEM_ObjectBroker &theBroker)
{
  return 0;
}

 

