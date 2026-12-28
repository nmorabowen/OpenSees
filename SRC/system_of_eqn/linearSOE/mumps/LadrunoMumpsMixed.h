// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno WP-194 -- mixed-precision MUMPS for MumpsParallelSolver
// (`system Mumps ... -precision single [-refine k]`). ADR:
// Ladruno_implementation/194_ladruno_mumps_mixed_precision_adr.md.
//
// WHAT IT IS. The distributed double-precision matrix the SOE assembled is
// copied to float and factored by SMUMPS (single precision). Each solve sends
// the double right-hand side through the float factor and returns a double
// correction. Assembly, the residual and the Newton update stay double: the
// nonlinear algorithm evaluates the exact residual every iteration, so the
// single-precision factor only changes the iteration path (an inexact Newton
// direction), as BLR and WP-188 factor reuse already do. `-refine k` adds k
// classical mixed-precision refinement steps inside the solve (residual
// b - A x in double against the assembled double matrix, correction through
// the float factor); default 0, because Newton refines.
//
// Ladruno WP-260g (ADR-260 amendment, `-precision single -refine gmres`):
//   * distributed FP64 Ruiz equilibration D_r A D_c before the float cast
//     (on by default in this mode; `-noRuiz` turns it off);
//   * one SMUMPS solve per call (k = 0), then the componentwise backward
//     error  omega = max_i |b - A x|_i / (|A||x| + |b|)_i  in double, against
//     the ASSEMBLED |A| (entries held by several ranks are summed before the
//     absolute value is taken, see setupSharedEntries());
//   * ONE guard tau for every solve (default sqrt(u_single) = 2^-12, set with
//     `-omegaGuard`): omega <= tau accepts; above it, restarted distributed
//     FP64 GMRES-IR (right-preconditioned by the float factor, true double
//     residual and omega recomputed at every restart) runs until omega <= tau,
//     for at most kIRSteps restarts;
//   * anything else -- a non-finite value, an SMUMPS error, a float overflow,
//     a GMRES breakdown, or omega still above tau -- returns
//     LADRUNO_MIXED_NEED_FP64 and MumpsParallelSolver solves in DMUMPS.
//   Why tau = sqrt(u_single), and why one value for fresh and reused
//   factors: ADR-194 section 9. Under WP-188 reuse the SOE matrix IS the
//   factored matrix, so omega measures the FP32 solve against the same A
//   whether the factor is fresh or reused.
//
// COLLECTIVE. Every method below that talks to MUMPS or reduces is collective
// over the solver's communicator, exactly as the DMUMPS calls it replaces.
// Every branch that chooses between collectives is taken on a value that is
// the same on all ranks (an INFOG, an Allreduce, or a rank-0 Bcast).
//
// Compiled only when the build found single-precision MUMPS (libsmumps +
// smumps_c.h; CMake defines _LADRUNO_SMUMPS). Without it the option is refused
// at the `system` command (MumpsParallelSolver::singlePrecisionAvailable()).
#ifndef LadrunoMumpsMixed_h
#define LadrunoMumpsMixed_h

#ifdef _LADRUNO_SMUMPS

#include <mpi.h>
#include <vector>
extern "C" {
#include <smumps_c.h>
}

// WP-260g: returned by solve() in gmres mode when the caller must solve this
// system in double precision instead (MumpsParallelSolver's FP64 fallback).
// The same on every rank by construction.
#define LADRUNO_MIXED_NEED_FP64 (-9999)

struct LadrunoMumpsControls {
  int    icntl7;
  int    icntl14;
  int    icntl35;
  double cntl7;
  int    printStats;
  // WP-260g
  int    gmresMode;     // 0: WP-194 classical -refine k; 1: k=0 + omega guard + GMRES-IR
  int    useRuiz;       // distributed FP64 Ruiz equilibration before the float cast
  double omegaGuard;    // tau, the one acceptance bound on omega
  int    gmresRestart;  // Krylov dimension per GMRES-IR restart
};

class LadrunoMumpsMixed
{
 public:
  explicit LadrunoMumpsMixed(int refineSteps);
  ~LadrunoMumpsMixed();

  // JOB=-2 on the live instance, if any (collective). Next solve re-initializes.
  void terminate(void);
  // WP-260g: terminate() and free every buffer sized by n or nnz (the float
  // copy of A, Ruiz, the shared-entry merge, the GMRES bases). Collective.
  // The FP64 fallback calls it so that the SMUMPS factor is never held next
  // to the DMUMPS one.
  void release(void);
  // the sparsity pattern changed (SOE setSize): analyse again at the next solve
  void requestAnalysis(void) { needsAnalysis = true; sharedReady = false; }

  // Collective over comm. rowA/colA/A: this rank's local triplets, 0-based
  // (never modified; 1-based copies are kept internally). B and X are read and
  // written on rank 0 only. `factored` is the SOE flag: false -> convert +
  // factor (JOB=2) first; true -> reuse the kept float factor.
  // Returns 0; in classical mode a negative MUMPS or conversion error; in
  // gmres mode LADRUNO_MIXED_NEED_FP64 for every failure.
  int solve(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
	    const int *colA, const double *A, const double *B, double *X,
	    bool &factored, const LadrunoMumpsControls &c);

  int refineSteps(void) const { return refine; }
  const char *lastFallbackReason(void) const { return fallbackReason; }
  double lastOmega(void) const { return lastOmegaVal; }

  // WP-260g: rank-0 summary of the run (counts, omega distribution, timings).
  // Not collective. Printed once, by the destructor at the latest.
  void printSummary(void);

  // GMRES-IR restarts (outer steps; each recomputes the true double residual
  // and omega before deciding)
  static const int kIRSteps = 3;
  // omega histogram: log10(omega) in [kHistLo, kHistLo + kHistBins/10), 0.1 decade
  static const int kHistBins = 200;
  static const int kHistLo = -18;

 private:
  int  initialize(MPI_Comm comm, int sym, const LadrunoMumpsControls &c);
  void setControls(const LadrunoMumpsControls &c);
  void buildOneBased(int nnz, const int *rowA, const int *colA);
  void computeRuiz(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
		   const int *colA, const double *A);
  int  convert(int nnz, const int *rowA, const int *colA, const double *A,
	       bool useRuiz, MPI_Comm comm);
  int  report(const char *phase);
  int  floatSolve(int n);                       // JOB=3 on rhsF (rank 0)
  // M^{-1} v: scaled float RHS through the float factor, double result.
  // rhsIn and solOut are read / written on rank 0 only. Collective.
  int  applyPrecond(int n, bool useRuiz, const double *rhsIn, double *solOut);
  void residual(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
		const int *colA, const double *A, const double *B,
		const double *X);               // r = B - A X into rbuf (rank 0)
  // WP-260g: r = B - A X into rbuf AND omega, in one pass (one Bcast of X, one
  // Reduce of 2n). Returns omega on rank 0 (+inf if anything is non-finite),
  // 0 elsewhere; etaOut = ||r||inf / ||B||inf on rank 0.
  double residualAndOmega(MPI_Comm comm, int sym, int n, int nnz,
			  const int *rowA, const int *colA, const double *A,
			  const double *B, const double *X, double &etaOut);
  // WP-260g: once per pattern, find the triplets more than one rank may hold
  // and gather their (row, col) to rank 0; once per factorization, gather
  // their values there and sum them, so that |A| in omega's denominator is
  // |sum of the contributions|, not the optimistic sum of |contributions|.
  void setupSharedEntries(MPI_Comm comm, int n, int nnz, const int *rowA,
			  const int *colA);
  void gatherSharedValues(MPI_Comm comm, const double *A);
  // WP-260g: restarted GMRES-IR. On entry rbuf (rank 0) holds r = B - A X and
  // omega0 is its omega; on return X is updated and omegaOut is the omega of
  // the final X. Returns 0 (omega <= tau) or LADRUNO_MIXED_NEED_FP64.
  int  gmresIR(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
	       const int *colA, const double *A, const double *B, double *X,
	       const LadrunoMumpsControls &c, double omega0, double &omegaOut);
  // one GMRES(m) cycle on A d = r (r in rbuf on rank 0), X += d on rank 0.
  // The Krylov vectors are distributed by contiguous row blocks. Returns 0, or
  // LADRUNO_MIXED_NEED_FP64 on a breakdown or a non-finite value.
  int  gmresCycle(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
		  const int *colA, const double *A, double *X, bool useRuiz,
		  int m, double relTol, int &itersOut);
  // deterministic sum over ranks (Reduce to 0, then Bcast): every rank gets
  // the same bits, so every rank takes the same branch on the result
  void allSum(MPI_Comm comm, double *v, int count);
  void setupBlocks(MPI_Comm comm, int n);
  void recordOmega(double omegaK0);

  SMUMPS_STRUC_C sid;
  bool init;
  bool needsAnalysis;
  int  refine;
  int  rank;
  int  nproc;

  std::vector<int> irn1, jcn1;                  // 1-based copies for SMUMPS

  float  *aF;   int aFsize;                     // float copy of the local A
  float  *rhsF; int rhsSize;                    // rank-0 float RHS / solution
  double *xw;   double *yw; double *rbuf; int wSize;  // work (n)

  // WP-260g: Ruiz scaling (replicated, length n) and the shared-entry merge
  std::vector<double> dr, dc, rcMax;
  bool sharedReady;
  std::vector<int> sharedK;                     // local triplets other ranks may hold too
  std::vector<char> excl;                       // 1 = no other rank holds this triplet
  std::vector<int> shCounts, shDispls;          // Gatherv layout (rank 0)
  std::vector<int> shMap;                       // gathered position -> unique entry (rank 0)
  std::vector<int> shRow, shCol;                // unique shared entries (rank 0)
  std::vector<double> shAbs;                    // |assembled value| (rank 0)
  std::vector<double> shSend, shRecv;
  std::vector<double> fused, fusedOut;          // [A x, |A||x|] partials / sums

  // WP-260g: GMRES work, Krylov vectors distributed by row blocks
  std::vector<int> blkCounts, blkDispls;
  int blkLo, blkN;
  std::vector<double> V, Z, wLoc, fullV, fullZ, ycoef;

  // `-stats` bookkeeping (wall clock, max over ranks), WP-190 labels
  double tAnalysis, tSolveSum;
  int    nSolveSum;
  bool   firstSolveAfterFactor;

  // WP-260g counters and the omega distribution (rank 0, bounded memory)
  long   nFac, nSolve, nRuiz, nGuardTrips, nIRSteps, nGmresIters, nAccepted, nOmega;
  double maxOmegaK0, maxOmegaFinal;
  long   omegaHist[kHistBins];
  double tFactorPureSum, tPreFactorWaitSum, tRuizSum, tTrsvSum, tOmegaSum, tGmresSum;
  double lastOmegaVal;
  const char *fallbackReason;
  bool   summaryPrinted;
};

#endif // _LADRUNO_SMUMPS
#endif
