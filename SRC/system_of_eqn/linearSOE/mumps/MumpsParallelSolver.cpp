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
// $Date: 2008-04-01 00:35:04 $
// $Source: /usr/local/cvs/OpenSees/SRC/system_of_eqn/linearSOE/mumps/MumpsParallelSolver.cpp,v $

// Written: fmk 
// Created: 02/06
                                                                        
// Description: This file contains the implementation of MumpsParallelSolver

#include <MumpsParallelSolver.h>
#include <MumpsParallelSOE.h>
#include <LadrunoMumpsMixed.h>   // Ladruno WP-194 (empty unless _LADRUNO_SMUMPS)
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>
#include <ID.h>
#include <iostream>
#include <cmath>       // Ladruno WP-260g: std::ldexp
#include <cstring>     // Ladruno WP-260g: std::strstr

#define ICNTL(I) icntl[(I)-1] /* macro s.t. indices match documentation */
#define CNTL(I)  cntl[(I)-1]  /* Ladruno ADR-75 P2: same for the real controls */

#include <mpi.h>

MumpsParallelSolver::MumpsParallelSolver(int ICNTL7, int ICNTL14,
					 int ICNTL35, double CNTL7,
					 int PrintStats)
  :LinearSOESolver(SOLVER_TAGS_MumpsParallelSolver),
   theMumpsSOE(0), rank(0), np(0), theComm(MPI_COMM_WORLD)  // Ladruno ADR43 P3a
{
  memset(&id, 0, sizeof(id));

  icntl7 = ICNTL7;
  icntl14 = ICNTL14;
  icntl35 = ICNTL35;   // Ladruno ADR-75 P2 (BLR; 0 = off = stock behavior)
  cntl7 = CNTL7;
  printStats = PrintStats;   // Ladruno ADR-75 P2b
  tAnalysis = -1.0;          // WP-190
  tSolveSum = 0.0;
  nSolveSum = 0;
  init = false;
  needsSetSize = false;
  precision = 0;       // Ladruno WP-194: double unless -precision single
  refineSteps = 0;
  theMixed = 0;
  // Ladruno WP-260g: gmres mode off until setMixedOptions(); FP64 fallback idle
  mixedGmres = 0;
  mixedRuiz = 1;
  mixedOmegaGuard = defaultOmegaGuard();
  mixedRestart = defaultGmresRestart();
  mixedNeedsAnalysis = true;
  fp64Active = false;
  fp64Sticky = false;
  tangentFellBack = false;
  consecutiveFallbacks = 0;
  nFp64Fallbacks = 0;
  nDmumpsFac = 0;
  nDmumpsSolve = 0;
  tPreFactorWaitSum = 0.0;
  tFactorPureSum = 0.0;
  tSolveSumTotal = 0.0;
}

MumpsParallelSolver::MumpsParallelSolver(int mpi_comm, int ICNTL7, int ICNTL14,
					 int ICNTL35, double CNTL7,
					 int PrintStats)
  :LinearSOESolver(SOLVER_TAGS_MumpsParallelSolver),
   theMumpsSOE(0), rank(0), np(0), theComm(MPI_COMM_WORLD)  // Ladruno ADR43 P3a
{
  memset(&id, 0, sizeof(id));

  icntl14 = ICNTL14;
  icntl7 = ICNTL7;
  icntl35 = ICNTL35;   // Ladruno ADR-75 P2
  cntl7 = CNTL7;
  printStats = PrintStats;   // Ladruno ADR-75 P2b
  init = false;
  needsSetSize = false;
  precision = 0;       // Ladruno WP-194: double unless -precision single
  refineSteps = 0;
  theMixed = 0;
  // Ladruno WP-260g: gmres mode off until setMixedOptions(); FP64 fallback idle
  mixedGmres = 0;
  mixedRuiz = 1;
  mixedOmegaGuard = defaultOmegaGuard();
  mixedRestart = defaultGmresRestart();
  mixedNeedsAnalysis = true;
  fp64Active = false;
  fp64Sticky = false;
  tangentFellBack = false;
  consecutiveFallbacks = 0;
  nFp64Fallbacks = 0;
  nDmumpsFac = 0;
  nDmumpsSolve = 0;
  tPreFactorWaitSum = 0.0;
  tFactorPureSum = 0.0;
  tSolveSumTotal = 0.0;
}

// Ladruno ADR43 P3a: point MUMPS at an arbitrary communicator. Any existing
// MUMPS instance is torn down so the next solve re-initializes on the new comm.
int
MumpsParallelSolver::setCommunicator(MPI_Comm comm)
{
  if (comm == MPI_COMM_NULL) {
    opserr << "WARNING MumpsParallelSolver::setCommunicator - MPI_COMM_NULL "
	   << "(this rank is not a member of the sub-communicator); ignored\n";
    return -1;
  }

  if (init == true) {
    id.job = -2;
    dmumps_c(&id); /* Terminate instance on the old comm */
    init = false;
  }
#ifdef _LADRUNO_SMUMPS
  if (theMixed != 0)
    theMixed->terminate();   // Ladruno WP-194: the float instance too
#endif

  theComm = comm;
  needsSetSize = true;
  mixedNeedsAnalysis = true;   // Ladruno WP-260g

  // A factorization from the old comm is meaningless on the new one; without
  // this, a reconfigure-after-solve with no intervening zeroA() would issue a
  // solve-only JOB=3 on a re-analyzed-but-unfactored instance.
  if (theMumpsSOE != 0)
    theMumpsSOE->factored = false;

  return 0;
}


// WP-190: solves that ran after the last stats print (the final factor's
// lifetime) have no later block to ride in; flush them once at teardown.
void
MumpsParallelSolver::reportSolveTail(void)
{
  if (printStats == 0 || init == false || nSolveSum == 0)
    return;
  // Not collective on purpose: teardown order across ranks is not guaranteed,
  // so this reports rank 0's own time (no max over ranks).
  if (rank == 0) {
    opserr << "MUMPS solve tail: t_solve s (rank 0, n) = " << tSolveSum << ", "
	   << nSolveSum << "\n";
    // Ladruno WP-260g/P1: run totals of the DMUMPS path (the A/B arm numbers)
    if (nDmumpsFac > 0)
      opserr << "MUMPS DMUMPS summary (rank 0):\n"
	     << "  n_dmumps_fac                 = " << nDmumpsFac << "\n"
	     << "  n_dmumps_solve               = " << nDmumpsSolve << "\n"
	     << "  t_pre_factor_wait_sum s (r0) = " << tPreFactorWaitSum << "\n"
	     << "  t_factor_pure_sum s (r0)     = " << tFactorPureSum << "\n"
	     << "  t_solve_sum s (r0)           = " << tSolveSumTotal << "\n";
  }
  tSolveSum = 0.0;
  nSolveSum = 0;
}

MumpsParallelSolver::~MumpsParallelSolver()
{
  // MPI may already be finalized when a static solver is destroyed.
  int mpiFinal = 0;
  MPI_Finalized(&mpiFinal);
  if (!mpiFinal)
    reportSolveTail();
  // Ladruno WP-260g: the fallback record, whether or not it ever fired
  if (!mpiFinal && precision != 0 && mixedGmres != 0 && commRank() == 0)
    opserr << "MUMPS mixed FP64 fallbacks (rank 0): n_fp64_fallbacks = " << nFp64Fallbacks
	   << ", fp64_for_rest_of_run = " << (fp64Sticky ? 1 : 0) << "\n";
  id.job=-2;
  if (init == true)
    dmumps_c(&id); /* Terminate instance */
#ifdef _LADRUNO_SMUMPS
  delete theMixed;   // Ladruno WP-194: terminates the SMUMPS instance
#endif
}

int
MumpsParallelSolver::initializeMumps()
{
  if (needsSetSize == false)	{
    return 0;
  }
  else {

    if (init == true) {
      id.job=-2; 
      dmumps_c(&id); /* Terminate instance */
      init = false;
    } 
    
    id.job = -1;
      
    id.par = 1; // host involved in calcs
    id.sym = theMumpsSOE->matType;
    
    // Ladruno ADR43 P3a: honor a sub-communicator set via setCommunicator().
    // The historical _OPENMPI "0" magic value means "MUMPS's own COMM_WORLD",
    // so it is only valid when we are actually running on the world comm.
#ifdef _OPENMPI
    //    id.comm_fortran=-987654;
    if (theComm == MPI_COMM_WORLD)
      id.comm_fortran = 0;
    else
      id.comm_fortran = MPI_Comm_c2f(theComm);
#else
    id.comm_fortran = MPI_Comm_c2f(theComm);
#endif

    id.ICNTL(5) = 0; id.ICNTL(18) = 3;

    dmumps_c(&id);

    MPI_Comm_rank(theComm, &rank);   // Ladruno ADR43 P3a
    MPI_Comm_size(theComm, &np);     // Ladruno ADR43 P3a
    
    init = true;
    
    // parallel solver; distributed i/p matrix A
    id.ICNTL(5) = 0; id.ICNTL(18) = 3;
    
    // No outputs 
    //  id.ICNTL(1)=-1; id.ICNTL(2)=-1; id.ICNTL(3)=-1; id.ICNTL(4)=0; 
    id.ICNTL(1) = -1; id.ICNTL(2) = -1; id.ICNTL(3) = -1; id.ICNTL(4) = 3;
    //id.ICNTL(1) = 1; id.ICNTL(2) = 1; id.ICNTL(3) = 1; id.ICNTL(4) = 3;
    
    id.ICNTL(14) = icntl14;
    id.ICNTL(7) = icntl7;
    // Ladruno ADR-75 P2: Block Low-Rank. MUST be set before the ANALYSIS
    // (job=1) as well as the factorization -- MUMPS uses it when planning the
    // assembly tree. icntl35=0 leaves the stock (full-rank) path untouched.
    id.ICNTL(35) = icntl35;
    if (cntl7 != 0.0)
      id.CNTL(7) = cntl7;

    int nnz = theMumpsSOE->nnz;
    int *colA = theMumpsSOE->colA;
    int *rowA = theMumpsSOE->rowA;
    
    // Ladruno WP-260a (R13-2 Option B): build persistent 1-based copies of
    // rowA/colA once per setSize(). rowA/colA remain permanently 0-based.
    if (nnz > 0) {
      irn1.resize(static_cast<size_t>(nnz));
      jcn1.resize(static_cast<size_t>(nnz));
      for (int i = 0; i < nnz; i++) {
        irn1[i] = rowA[i] + 1;
        jcn1[i] = colA[i] + 1;
      }
    } else {
      std::vector<int>().swap(irn1);
      std::vector<int>().swap(jcn1);
    }
    
    // analyze the matrix
    id.n = theMumpsSOE->size;
    id.nz_loc = theMumpsSOE->nnz;
    id.irn_loc = irn1.empty() ? 0 : irn1.data();
    id.jcn_loc = jcn1.empty() ? 0 : jcn1.data();
    id.a_loc = theMumpsSOE->A;
    
    // Call the MUMPS package to analyze the system
    id.job = 1;
    double tA0 = (printStats != 0) ? MPI_Wtime() : 0.0;   // WP-190
    dmumps_c(&id);
    if (printStats != 0)
      tAnalysis = MPI_Wtime() - tA0;
    
    int info = id.infog[0];
    int info2   = id.infog[1];
    if (info != 0) {	
      opserr << "WARNING MumpsParallelSolver::setSize(void)- ";
      opserr << " Error " << info << " returned in substitution dmumps()\n";
      switch(info) {
      case -2:
	opserr << "nz " << info2 << " out of range\n";
	break;
      case -5:
	opserr << " out of memory allocation error\n";
	break;
      case -6:  
	opserr << " cause: Matrix is Singular in Structure: check your model\n";
	break;
      case -7:
	opserr << " out of memory allocation error\n";
	break;
      case -8:
	opserr << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
	break;
      case -9:
	opserr << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
	break;
      case -10:  
	opserr << " cause: Matrix is Singular Numerically\n";
	break;
      case -13:
	opserr << " out of memory wanted " << info2 << " (if < 0 mult absolute by 1 million)\n";
	break;
      default:
	opserr << " mumps returned infog[0] and infog[1] error codes: " << info << " and " << info2;
      }
    }

    if (info < 0)
      return info;
    
    needsSetSize = false;
    
    return info;
  }
}

int
MumpsParallelSolver::solveAfterInitialization(void)
{
  int n = theMumpsSOE->size;
  int nnz = theMumpsSOE->nnz;
  double *A = theMumpsSOE->A;
  double *X = theMumpsSOE->X;
  double *B = theMumpsSOE->B;

  // parallel solver; distributed i/p matrix A
  id.ICNTL(5)=0; id.ICNTL(18)=3; 

  // No outputs 
  id.ICNTL(1)=-1; id.ICNTL(2)=-1; id.ICNTL(3)=-1; id.ICNTL(4)=0;
  //id.ICNTL(1) = 1; id.ICNTL(2) = 1; id.ICNTL(3) = 1; id.ICNTL(4) = 3;


  id.ICNTL(14)=icntl14;
  id.ICNTL(7)=icntl7;
  id.ICNTL(35)=icntl35;                 // Ladruno ADR-75 P2 (BLR)
  if (cntl7 != 0.0)
    id.CNTL(7) = cntl7;

  if (rank == 0) {
    id.n   = n; 
    for (int i=0; i<n; i++) {
      X[i] = B[i];
    }
    id.rhs = X;
  } 

  // Ladruno WP-260a (R13-2 Option B): pass persistent 1-based irn1/jcn1 built
  // once in initializeMumps() -- zero per-solve index shifting on JOB=2/3/5.
  id.nz_loc  = nnz; 
  id.irn_loc = irn1.empty() ? 0 : irn1.data();
  id.jcn_loc = jcn1.empty() ? 0 : jcn1.data();
  id.a_loc   = A; 

  if (theMumpsSOE->factored == false) {

    // Call the MUMPS package to factor & solve the system
    // WP-190: with stats on, JOB=5 is issued as its two halves (JOB=2 then
    // JOB=3, which is what MUMPS defines JOB=5 to be) so each phase can be
    // timed. With stats off the single JOB=5 call is unchanged.
    double tFactor = 0.0;
    double tPreWait = 0.0;      // Ladruno WP-260g/P1: wait for the slowest rank's
    double tFactorPure = 0.0;   // assembly, separated from the factorization
    if (printStats != 0) {
      double tb0 = MPI_Wtime();
      MPI_Barrier(theComm);
      double tb1 = MPI_Wtime();
      tPreWait = tb1 - tb0;
      id.job = 2;
      dmumps_c(&id);
      tFactorPure = MPI_Wtime() - tb1;
      tFactor = tPreWait + tFactorPure;
      if (id.infog[0] >= 0) {
	nDmumpsFac++;
	tPreFactorWaitSum += tPreWait;
	tFactorPureSum += tFactorPure;
      }
    } else {
      id.job = 5;
      dmumps_c(&id);
    }
    // Ladruno WP-260a (R14-4 amended, ported from OpenSees/OpenSees@5e16c31cd8):
    // only a successful factorization may be reused by a later job 3.
    theMumpsSOE->factored = (id.infog[0] >= 0);

    // Ladruno ADR-75 P2b: `-stats`. BLR's entire justification is FACTOR
    // MEMORY, which is otherwise completely invisible from OpenSees -- with no
    // way to tell whether compression did anything on a given model. MUMPS
    // convention: a NEGATIVE INFOG entry means -value * 10^6.
    // Ladruno WP-260a: guard on id.infog[0] >= 0 (global across ranks,
    // collective-safe) so a failed JOB=2 does not print garbage stats.
    if (printStats != 0 && id.infog[0] >= 0) {
      // WP-190: collective max over ranks; outside the rank-0 guard.
      // Ladruno WP-260g/P1: + the barrier wait and the pure factorization
      // (max, and min below), as the SMUMPS block prints them.
      double tmax[5] = { tAnalysis, tFactor, tSolveSum, tPreWait, tFactorPure };
      MPI_Allreduce(MPI_IN_PLACE, tmax, 5, MPI_DOUBLE, MPI_MAX, theComm);
      double tmin[2] = { tPreWait, tFactorPure };
      MPI_Allreduce(MPI_IN_PLACE, tmin, 2, MPI_DOUBLE, MPI_MIN, theComm);
      int nSolves = nSolveSum;
      bool hadAnalysis = (tmax[0] >= 0.0);
      tAnalysis = -1.0;
      tSolveSum = 0.0;
      nSolveSum = 0;
      if (rank == 0) {
      double fEntries = (double)id.infog[8];              // INFOG(9)
      if (fEntries < 0) fEntries = -fEntries * 1.0e6;
      opserr << "MUMPS stats: n=" << id.n
	     << " BLR(ICNTL35)=" << icntl35;
      if (icntl35 != 0)
	opserr << " eps(CNTL7)=" << cntl7;
      opserr << "\n";
      opserr << "  factor entries INFOG(9)   = " << fEntries << "\n";
      opserr << "  factor MB/proc INFOG(21)  = " << id.infog[20] << "  (max over procs)\n";
      opserr << "  factor MB tot  INFOG(22)  = " << id.infog[21] << "  (sum over procs)\n";
      opserr << "  elim flops     RINFOG(3)  = " << id.rinfog[2] << "\n";
      // MUMPS reports the BLR-compressed vs full-rank factor/flop comparison in
      // RINFOG(14)/RINFOG(15) when ICNTL(35) is active; printed raw and clearly
      // labelled so the numbers are checkable against the MUMPS guide rather
      // than silently reinterpreted here.
      if (icntl35 != 0) {
	opserr << "  BLR RINFOG(14)            = " << id.rinfog[13] << "\n";
	opserr << "  BLR RINFOG(15)            = " << id.rinfog[14] << "\n";
      }
      // WP-190 wall-clock phase timings (max over ranks). Analysis only when
      // it ran since the previous print; solves = JOB=3 calls since the
      // previous print. A reused (skipped) factorization prints nothing.
      if (hadAnalysis)
	opserr << "  t_analysis s (max)  = " << tmax[0] << "\n";
      opserr << "  t_pre_factor_wait s (min/max/r0) = "
	     << tmin[0] << " / " << tmax[3] << " / " << tPreWait << "\n";
      opserr << "  t_factor_pure s (min/max/r0)     = "
	     << tmin[1] << " / " << tmax[4] << " / " << tFactorPure << "\n";
      opserr << "  t_factor s (max)    = " << tmax[1] << "\n";
      opserr << "  t_solve s (max, n)  = " << tmax[2] << ", " << nSolves << "\n";
      }
    }

    // WP-190: second half of the split JOB=5 (stats on only).
    if (printStats != 0 && id.infog[0] >= 0) {
      id.job = 3;
      double t0 = MPI_Wtime();
      dmumps_c(&id);
      double dt = MPI_Wtime() - t0;
      tSolveSum += dt;
      nSolveSum++;
      tSolveSumTotal += dt;       // Ladruno WP-260g/P1 run totals
      nDmumpsSolve++;
    }

  } else {

    // Call the MUMPS package to solve the system
    id.job = 3;
    double t0 = (printStats != 0) ? MPI_Wtime() : 0.0;   // WP-190
    dmumps_c(&id);
    if (printStats != 0) {
      double dt = MPI_Wtime() - t0;
      tSolveSum += dt;
      nSolveSum++;
      tSolveSumTotal += dt;       // Ladruno WP-260g/P1 run totals
      nDmumpsSolve++;
    }
  }	

  int info = id.infog[0];
  int info2   = id.infog[1];
  if (info != 0) {	
    opserr << "WARNING MumpsParallelSolver::solve(void)- ";
    opserr << " Error " << info << " returned in substitution dmumps()\n";
    switch(info) {
    case -2:
      opserr << "nz " << info2 << " out of range\n";
      break;
    case -5:
      opserr << " out of memory allocation error\n";
      break;
    case -6:  
      opserr << " cause: Matrix is Singular in Structure: check your model\n";
      break;
    case -7:
      opserr << " out of memory allocation error\n";
      break;
    case -8:
      opserr << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
      break;
    case -9:
      opserr << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
      break;
    case -10:  
      opserr << " cause: Matrix is Singular Numerically\n";
      break;
    case -13:
      opserr << " out of memory wanted " << info2 << " (if < 0 mult absolute by 1 million)\n";
      break;
    default:
      opserr << " mumps returned infog[0] and infog[1] error codes: " << info << " and " << info2;
    }
    return info;
  }

  return 0;
}

int
MumpsParallelSolver::solve(void)
{
	// Ladruno WP-194: -precision single takes its own path; the DMUMPS path
	// below is untouched (and never initialized) when it is on.
	if (precision != 0)
		return solveMixed();

	int initializationResult = initializeMumps();

	if (initializationResult == 0)
		return solveAfterInitialization();
	else
		return initializationResult;
}

int
MumpsParallelSolver::setSize(void)
{
  needsSetSize = true;
  mixedNeedsAnalysis = true;   // Ladruno WP-260g: SMUMPS keeps its own flag
  return 0;
}

int
MumpsParallelSolver::sendSelf(int cTag, Channel &theChannel)
{
  // Ladruno ADR-75 P2: icntl35 (BLR mode) rides along, else the subordinate
  // ranks would factor FULL-RANK while P0 factors BLR -- an inconsistent
  // distributed factorization. cntl7 (a double) goes in its own Vector.
  ID icntlData(4);   // WP-190: +printStats (the timing reductions are collective)

  icntlData(0) = icntl7;
  icntlData(1) = icntl14;
  icntlData(2) = icntl35;
  icntlData(3) = printStats;
  theChannel.sendID(0, cTag, icntlData);

  Vector cntlData(1);
  cntlData(0) = cntl7;
  theChannel.sendVector(0, cTag, cntlData);

  // Ladruno WP-194: precision + refine ride in their own ID, after the
  // controls, so the SP subordinate ranks factor in the same precision as P0
  // (a DMUMPS/SMUMPS instance pair across ranks would deadlock or mis-solve).
  ID precData(2);
  precData(0) = precision;
  precData(1) = refineSteps;
  theChannel.sendID(0, cTag, precData);

  // Ladruno WP-260g: the -refine gmres options ride after precision, else the
  // SP subordinates would run k=0 with a different guard, Ruiz or restart than
  // P0 -- and the GMRES-IR / fallback decisions are collective.
  ID mixData(3);
  mixData(0) = mixedGmres;
  mixData(1) = mixedRuiz;
  mixData(2) = mixedRestart;
  theChannel.sendID(0, cTag, mixData);
  Vector mixGuard(1);
  mixGuard(0) = mixedOmegaGuard;
  theChannel.sendVector(0, cTag, mixGuard);

  return 0;
}

int
MumpsParallelSolver::recvSelf(int ctag,
		      Channel &theChannel, 
		      FEM_ObjectBroker &theBroker)
{
  // Ladruno ADR-75 P2: must mirror sendSelf exactly (3 ints + 1 double).
  ID icntlData(4);   // WP-190

  theChannel.recvID(0, ctag, icntlData);

  icntl7 = icntlData(0);
  icntl14 = icntlData(1);
  icntl35 = icntlData(2);
  printStats = icntlData(3);

  Vector cntlData(1);
  theChannel.recvVector(0, ctag, cntlData);
  cntl7 = cntlData(0);

  // Ladruno WP-194: mirror of sendSelf
  ID precData(2);
  theChannel.recvID(0, ctag, precData);
  if (this->setPrecision(precData(0), precData(1)) < 0)
    return -1;

  // Ladruno WP-260g: mirror of sendSelf
  ID mixData(3);
  theChannel.recvID(0, ctag, mixData);
  Vector mixGuard(1);
  theChannel.recvVector(0, ctag, mixGuard);
  if (precData(0) != 0 &&
      this->setMixedOptions(mixData(0), mixData(1), mixGuard(0), mixData(2)) < 0)
    return -1;

  return 0;
}

int 
MumpsParallelSolver::setLinearSOE(MumpsParallelSOE &theSOE)
{
  theMumpsSOE = &theSOE;
  return 0;
}

// ---------------------------------------------------------------------------
// Ladruno WP-194: mixed precision (LadrunoMumpsMixed.h for the design).

bool
MumpsParallelSolver::singlePrecisionAvailable(void)
{
#ifdef _LADRUNO_SMUMPS
  return true;
#else
  return false;
#endif
}

int
MumpsParallelSolver::setPrecision(int single, int refine)
{
  if (refine < 0)
    refine = 0;
  if (single == 0) {
#ifdef _LADRUNO_SMUMPS
    delete theMixed;
    theMixed = 0;
#endif
    precision = 0;
    refineSteps = 0;
    mixedGmres = 0;               // Ladruno WP-260g: double precision has no k=0 path
    fp64Active = false;
    fp64Sticky = false;
    // Ladruno WP-260a (R15-1): hold the invariant "irn1/jcn1 are valid
    // whenever needsSetSize is false" by construction so initializeMumps()
    // rebuilds them (and re-analyses DMUMPS) after a switch back to double.
    needsSetSize = true;
    if (theMumpsSOE != 0)
      theMumpsSOE->factored = false;
    return 0;
  }
#ifdef _LADRUNO_SMUMPS
  delete theMixed;
  theMixed = new LadrunoMumpsMixed(refine);
  precision = 1;
  refineSteps = refine;
  needsSetSize = true;
  mixedNeedsAnalysis = true;      // Ladruno WP-260g
  fp64Active = false;
  fp64Sticky = false;
  tangentFellBack = false;
  consecutiveFallbacks = 0;
  // Ladruno WP-260a: mixed path keeps its own SMUMPS buffers; release DMUMPS 1-based copies.
  std::vector<int>().swap(irn1);
  std::vector<int>().swap(jcn1);
  if (theMumpsSOE != 0)
    theMumpsSOE->factored = false;
  return 0;
#else
  opserr << "WARNING MumpsParallelSolver: -precision single needs single-precision MUMPS "
	 << "(libsmumps + smumps_c.h), which this build does not have\n";
  return -1;
#endif
}

double
MumpsParallelSolver::defaultOmegaGuard(void)
{
  // Ladruno WP-260g: tau = sqrt(u_single) = 2^-12 ~ 2.44e-4, with u_single =
  // 2^-24 the float unit roundoff. A k=0 solve with an FP32 LU of the
  // equilibrated matrix has omega ~ g * u_single (g the growth / conditioning
  // amplification); accepting while omega <= u_single^(1/2) accepts while
  // g <= u_single^(-1/2), i.e. while at least half of the float significand
  // survives the factorization. The same bound applies to a fresh solve and to
  // a solve against a reused (WP-188) factor: omega is measured against the
  // matrix in the SOE either way. ADR-194 section 8 has the derivation.
  return std::ldexp(1.0, -12);
}

int
MumpsParallelSolver::setMixedOptions(int gmresMode, int useRuiz, double omegaGuard,
				     int gmresRestart)
{
  if (!(omegaGuard > 0.0) || !std::isfinite(omegaGuard)) {
    opserr << "WARNING MumpsParallelSolver -omegaGuard must be positive and finite\n";
    return -1;
  }
  if (gmresRestart < 1) {
    opserr << "WARNING MumpsParallelSolver -gmresRestart must be >= 1\n";
    return -1;
  }
  if (gmresMode != 0 && precision == 0) {
    opserr << "WARNING MumpsParallelSolver -refine gmres needs -precision single\n";
    return -1;
  }
  mixedGmres = (gmresMode != 0) ? 1 : 0;
  mixedRuiz = (useRuiz != 0) ? 1 : 0;
  mixedOmegaGuard = omegaGuard;
  mixedRestart = gmresRestart;
  // the float matrix depends on the Ruiz choice: analyse and factor afresh
  mixedNeedsAnalysis = true;
  needsSetSize = true;
  fp64Active = false;
  fp64Sticky = false;
  tangentFellBack = false;
  consecutiveFallbacks = 0;
  if (theMumpsSOE != 0)
    theMumpsSOE->factored = false;
  return 0;
}

int
MumpsParallelSolver::commRank(void) const
{
  // the DMUMPS `rank` member is only set by initializeMumps(), which the
  // mixed path never calls unless it falls back
  int r = 0;
  MPI_Comm_rank(theComm, &r);
  return r;
}

void
MumpsParallelSolver::releaseDmumps(void)
{
  // Ladruno WP-260g: the FP64 instance is only a guest for one tangent; free
  // its factor before SMUMPS factors again, so the two never coexist.
  if (init == true) {
    id.job = -2;
    dmumps_c(&id);
    init = false;
  }
  needsSetSize = true;
  std::vector<int>().swap(irn1);
  std::vector<int>().swap(jcn1);
}

int
MumpsParallelSolver::solveFp64(void)
{
  int r = initializeMumps();
  if (r != 0)
    return r;
  return solveAfterInitialization();
}

int
MumpsParallelSolver::solveMixed(void)
{
#ifdef _LADRUNO_SMUMPS
  if (theMixed == 0 || theMumpsSOE == 0)
    return -1;

  LadrunoMumpsControls c;
  c.icntl7 = icntl7;
  c.icntl14 = icntl14;
  c.icntl35 = icntl35;
  c.cntl7 = cntl7;
  c.printStats = printStats;
  c.gmresMode = mixedGmres;
  c.useRuiz = mixedRuiz;
  c.omegaGuard = mixedOmegaGuard;
  c.gmresRestart = mixedRestart;

  if (mixedGmres == 0) {
    // WP-194 classical -refine k: unchanged
    if (needsSetSize) {
      theMixed->requestAnalysis();
      needsSetSize = false;
    }
    bool factored = theMumpsSOE->factored;
    int res = theMixed->solve(theComm, theMumpsSOE->matType, theMumpsSOE->size,
			      theMumpsSOE->nnz, theMumpsSOE->rowA, theMumpsSOE->colA,
			      theMumpsSOE->A, theMumpsSOE->B, theMumpsSOE->X,
			      factored, c);
    theMumpsSOE->factored = factored;
    if (res < 0) {
      // the next solve analyses and factors from scratch
      theMixed->requestAnalysis();
      theMumpsSOE->factored = false;
    }
    return res;
  }

  // ---- Ladruno WP-260g: k = 0 + omega guard + GMRES-IR, FP64 as the last resort.
  // DMUMPS uses needsSetSize; SMUMPS uses mixedNeedsAnalysis.
  if (fp64Sticky)
    return solveFp64();

  bool factored = theMumpsSOE->factored;
  if (fp64Active) {
    if (factored)
      return solveFp64();          // the rest of the tangent that fell back
    releaseDmumps();               // new tangent: back to SMUMPS
    fp64Active = false;
  }
  if (!factored) {                 // a new tangent starts
    if (!tangentFellBack)
      consecutiveFallbacks = 0;
    tangentFellBack = false;
  }

  if (mixedNeedsAnalysis) {
    theMixed->requestAnalysis();
    mixedNeedsAnalysis = false;
  }
  int res = theMixed->solve(theComm, theMumpsSOE->matType, theMumpsSOE->size,
			    theMumpsSOE->nnz, theMumpsSOE->rowA, theMumpsSOE->colA,
			    theMumpsSOE->A, theMumpsSOE->B, theMumpsSOE->X,
			    factored, c);
  theMumpsSOE->factored = factored;

  if (res == LADRUNO_MIXED_NEED_FP64) {
    // collective: every rank reaches the same verdict (omega and MUMPS INFOG
    // are global). Free the SMUMPS factor first, then factor in FP64.
    const char *why = theMixed->lastFallbackReason();
    double om = theMixed->lastOmega();
    nFp64Fallbacks++;
    consecutiveFallbacks++;
    tangentFellBack = true;
    theMixed->release();
    mixedNeedsAnalysis = true;
    if (consecutiveFallbacks >= kFp64StickyAfter)
      fp64Sticky = true;
    if (commRank() == 0) {
      opserr << "MUMPS mixed: FP64 fallback #" << nFp64Fallbacks << " (reason=" << why;
      if (std::strstr(why, "omega") != 0)
	opserr << ", omega=" << om;
      opserr << ") -- SMUMPS factor released, solving this tangent with DMUMPS\n";
      if (fp64Sticky)
	opserr << "MUMPS mixed: " << consecutiveFallbacks
	       << " consecutive tangents fell back -- DMUMPS for the rest of the run\n";
    }
    fp64Active = true;
    theMumpsSOE->factored = false;
    return solveFp64();
  }
  if (res < 0) {
    theMixed->requestAnalysis();
    theMumpsSOE->factored = false;
  }
  return res;
#else
  return -1;
#endif
}
