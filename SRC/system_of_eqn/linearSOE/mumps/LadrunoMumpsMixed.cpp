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

// Ladruno WP-194 -- mixed-precision MUMPS (SMUMPS factor, double residual).
// Ladruno WP-260g -- Ruiz + k=0 + one omega guard + GMRES-IR + FP64 fallback.
// See LadrunoMumpsMixed.h and
// Ladruno_implementation/194_ladruno_mumps_mixed_precision_adr.md (sections 1-9).

#include <LadrunoMumpsMixed.h>

#ifdef _LADRUNO_SMUMPS

#include <OPS_Globals.h>
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <limits>

#ifdef _WIN32
// ---------------------------------------------------------------------------
// Link shim. SMUMPS (ifx: upper-case externals, arguments by reference) calls
// the single-precision BLAS-1 routines SAXPY and SDOT. MKL's mkl_intel_lp64.lib
// defines each in one object together with the lower-case C names `saxpy` and
// `sdot` (and mkl_blas__saxpy/_sdot, which MKL's own cblas_* entry points call,
// so going through CBLAS pulls the same objects). The fork already defines both
// lower-case names itself (`saxpy(double*, double*, double, int)` in
// sparseSYM/utility.c, `sdot` in the in-tree METIS 4 util.c), so pulling those
// MKL objects fails the link with LNK2005. These two reference-BLAS
// implementations (Fortran semantics, negative increments included) resolve
// SAXPY/SDOT before MKL is searched. Callers: SMUMPS's BLR solve (ssol_lr)
// and MKL ScaLAPACK's single-precision PBLAS helpers (the root-node dense
// factorization); all BLAS-1 on vectors, while the factorization kernels
// (SGEMM/STRSM/...) still come from MKL. Linux builds are untested here.
// The lower-case fork functions are untouched and still bind as before.
static inline int ladrunoBlasStart(int n, int inc) { return (inc < 0) ? (1 - n) * inc : 0; }

extern "C" float SDOT(const int *n, const float *x, const int *incx, const float *y, const int *incy)
{
  float s = 0.0f;
  int nn = *n, ix = ladrunoBlasStart(nn, *incx), iy = ladrunoBlasStart(nn, *incy);
  for (int i = 0; i < nn; i++, ix += *incx, iy += *incy)
    s += x[ix] * y[iy];
  return s;
}

extern "C" void SAXPY(const int *n, const float *a, const float *x, const int *incx, float *y, const int *incy)
{
  int nn = *n;
  if (nn <= 0 || *a == 0.0f) return;
  int ix = ladrunoBlasStart(nn, *incx), iy = ladrunoBlasStart(nn, *incy);
  for (int i = 0; i < nn; i++, ix += *incx, iy += *incy)
    y[iy] += (*a) * x[ix];
}
#endif

#define ICNTL(I) icntl[(I)-1]
#define CNTL(I)  cntl[(I)-1]

// WP-260g: Ruiz sweeps per factorization (P1: 5 sweeps, 0.165 s per factor on
// the 278k-DOF production deck, 16 ranks).
static const int kRuizSweeps = 5;

static double
infNorm(const double *v, int n)
{
  double m = 0.0;
  for (int i = 0; i < n; i++) {
    double a = std::fabs(v[i]);
    if (a > m) m = a;
  }
  return m;
}

template <class T> static void
freeVec(std::vector<T> &v) { std::vector<T>().swap(v); }

LadrunoMumpsMixed::LadrunoMumpsMixed(int refineSteps)
  : init(false), needsAnalysis(true), refine(refineSteps), rank(0), nproc(1),
    aF(0), aFsize(0), rhsF(0), rhsSize(0), xw(0), yw(0), rbuf(0), wSize(0),
    sharedReady(false), blkLo(0), blkN(0),
    tAnalysis(-1.0), tSolveSum(0.0), nSolveSum(0), firstSolveAfterFactor(false),
    nFac(0), nSolve(0), nRuiz(0), nGuardTrips(0), nIRSteps(0), nGmresIters(0),
    nAccepted(0), nOmega(0), maxOmegaK0(0.0), maxOmegaFinal(0.0),
    tFactorPureSum(0.0), tPreFactorWaitSum(0.0), tRuizSum(0.0), tTrsvSum(0.0),
    tOmegaSum(0.0), tGmresSum(0.0), lastOmegaVal(0.0), fallbackReason(""),
    summaryPrinted(false)
{
  memset(&sid, 0, sizeof(sid));
  for (int b = 0; b < kHistBins; b++) omegaHist[b] = 0;
  if (refine < 0) refine = 0;
}

LadrunoMumpsMixed::~LadrunoMumpsMixed()
{
  // MPI may already be finalized when a static solver is destroyed; MUMPS'
  // JOB=-2 is collective and needs it.
  int mpiFinal = 0;
  MPI_Finalized(&mpiFinal);
  if (!mpiFinal) {
    printSummary();
    terminate();
  }
  delete [] aF;
  delete [] rhsF;
  delete [] xw;
  delete [] yw;
  delete [] rbuf;
}

void
LadrunoMumpsMixed::terminate(void)
{
  if (init) {
    sid.job = -2;
    smumps_c(&sid);
    init = false;
  }
  needsAnalysis = true;
  sharedReady = false;
}

void
LadrunoMumpsMixed::release(void)
{
  terminate();
  delete [] aF;   aF = 0;   aFsize = 0;
  delete [] rhsF; rhsF = 0; rhsSize = 0;
  delete [] xw;   xw = 0;
  delete [] yw;   yw = 0;
  delete [] rbuf; rbuf = 0; wSize = 0;
  freeVec(irn1); freeVec(jcn1);
  freeVec(dr); freeVec(dc); freeVec(rcMax);
  freeVec(sharedK); freeVec(excl); freeVec(shCounts); freeVec(shDispls);
  freeVec(shMap); freeVec(shRow); freeVec(shCol); freeVec(shAbs);
  freeVec(shSend); freeVec(shRecv); freeVec(fused); freeVec(fusedOut);
  freeVec(V); freeVec(Z); freeVec(wLoc); freeVec(fullV); freeVec(fullZ); freeVec(ycoef);
}

void
LadrunoMumpsMixed::setControls(const LadrunoMumpsControls &c)
{
  // same controls, same values as the DMUMPS path (MumpsParallelSolver)
  sid.ICNTL(5) = 0; sid.ICNTL(18) = 3;            // assembled, distributed input
  sid.ICNTL(1) = -1; sid.ICNTL(2) = -1; sid.ICNTL(3) = -1; sid.ICNTL(4) = 0;
  sid.ICNTL(14) = c.icntl14;
  sid.ICNTL(7) = c.icntl7;
  sid.ICNTL(35) = c.icntl35;                       // BLR in the float factor
  if (c.cntl7 != 0.0)
    sid.CNTL(7) = (float)c.cntl7;
}

int
LadrunoMumpsMixed::initialize(MPI_Comm comm, int sym, const LadrunoMumpsControls &c)
{
  terminate();
  sid.job = -1;
  sid.par = 1;
  sid.sym = sym;
#ifdef _OPENMPI
  if (comm == MPI_COMM_WORLD)
    sid.comm_fortran = 0;
  else
    sid.comm_fortran = MPI_Comm_c2f(comm);
#else
  sid.comm_fortran = MPI_Comm_c2f(comm);
#endif
  smumps_c(&sid);
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nproc);
  if (sid.infog[0] < 0)
    return report("initialization");
  init = true;
  setControls(c);
  return 0;
}

int
LadrunoMumpsMixed::report(const char *phase)
{
  int info = sid.infog[0];
  if (info >= 0)
    return 0;
  if (rank == 0) {
    int info2 = sid.infog[1];
    opserr << "WARNING MumpsParallelSolver -precision single: SMUMPS " << phase
	   << " failed, INFOG(1)=" << info << " INFOG(2)=" << info2;
    switch (info) {
    case -6:  opserr << " (matrix singular in structure)"; break;
    case -10: opserr << " (matrix numerically singular in single precision)"; break;
    case -8: case -9:
      opserr << " (work array too small: raise -ICNTL14)"; break;
    case -5: case -7: case -13:
      opserr << " (out of memory)"; break;
    default: break;
    }
    opserr << "\n";
  }
  return info;
}

void
LadrunoMumpsMixed::buildOneBased(int nnz, const int *rowA, const int *colA)
{
  if (nnz > 0) {
    irn1.resize(static_cast<size_t>(nnz));
    jcn1.resize(static_cast<size_t>(nnz));
    for (int i = 0; i < nnz; i++) {
      irn1[i] = rowA[i] + 1;
      jcn1[i] = colA[i] + 1;
    }
  } else {
    freeVec(irn1);
    freeVec(jcn1);
  }
}

// WP-260g: distributed Ruiz equilibration. Each sweep scales rows and columns
// by 1/sqrt of their largest entry (max over this rank's triplets, then a MAX
// Allreduce), so that after a few sweeps every |dr_i a_ij dc_j| <= 1 and the
// float cast loses only the relative rounding u_single per entry, with no
// overflow or flush to zero. Symmetric storage keeps dr == dc. The maxima use
// the per-rank contributions, not the assembled entries: any positive diagonal
// scaling is exact algebra (the solve undoes it), so this only affects how
// well the scaling balances, not the answer.
void
LadrunoMumpsMixed::computeRuiz(MPI_Comm comm, int sym, int n, int nnz,
			       const int *rowA, const int *colA, const double *A)
{
  if (n <= 0) return;
  dr.assign((size_t)n, 1.0);
  dc.assign((size_t)n, 1.0);
  rcMax.resize(2 * (size_t)n);
  double *rMax = rcMax.data();
  double *cMax = rcMax.data() + n;
  for (int sw = 0; sw < kRuizSweeps; sw++) {
    std::fill(rcMax.begin(), rcMax.end(), 0.0);
    for (int k = 0; k < nnz; k++) {
      int i = rowA[k], j = colA[k];
      double v = std::fabs(dr[i] * A[k] * dc[j]);
      if (v > rMax[i]) rMax[i] = v;
      if (v > cMax[j]) cMax[j] = v;
      if (sym != 0 && i != j) {
	if (v > rMax[j]) rMax[j] = v;
	if (v > cMax[i]) cMax[i] = v;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, rcMax.data(), 2 * n, MPI_DOUBLE, MPI_MAX, comm);
    if (sym != 0) {
      for (int i = 0; i < n; i++) {
	double m = (rMax[i] > cMax[i]) ? rMax[i] : cMax[i];
	if (m > 1.0e-300 && std::isfinite(m)) {
	  double s = 1.0 / std::sqrt(m);
	  dr[i] *= s;
	  dc[i] *= s;
	}
      }
    } else {
      for (int i = 0; i < n; i++) {
	if (rMax[i] > 1.0e-300 && std::isfinite(rMax[i])) dr[i] /= std::sqrt(rMax[i]);
	if (cMax[i] > 1.0e-300 && std::isfinite(cMax[i])) dc[i] /= std::sqrt(cMax[i]);
      }
    }
  }
  nRuiz++;
}

// A (Ruiz-scaled or not) -> float. A double entry beyond FLT_MAX would become
// inf and poison the factor; refuse instead (collectively: every rank must
// agree before JOB=1/2). Returns -1 on refusal; the caller decides whether that
// is an error (classical mode) or an FP64 fallback (gmres mode).
int
LadrunoMumpsMixed::convert(int nnz, const int *rowA, const int *colA,
			   const double *A, bool useRuiz, MPI_Comm comm)
{
  int need = (nnz > 0) ? nnz : 1;
  if (aFsize < need) {
    delete [] aF;
    aF = new float[need];
    aFsize = need;
  }
  int bad = 0;
  for (int i = 0; i < nnz; i++) {
    double a = useRuiz ? dr[rowA[i]] * A[i] * dc[colA[i]] : A[i];
    if (!(std::fabs(a) <= (double)FLT_MAX))   // also catches NaN
      bad = 1;
    aF[i] = (float)a;
  }
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, comm);
  return bad ? -1 : 0;
}

int
LadrunoMumpsMixed::floatSolve(int n)
{
  if (rank == 0) {
    sid.n = n;
    sid.rhs = rhsF;
  }
  sid.job = 3;
  smumps_c(&sid);
  return report("solve");
}

// M^{-1} v with M = D_r^{-1} (L U) D_c^{-1} (Ruiz) or M = L U: scale the
// double RHS by D_r and by its own infinity norm (keeps the float RHS clear of
// overflow and underflow), solve in float, undo both in double.
int
LadrunoMumpsMixed::applyPrecond(int n, bool useRuiz, const double *rhsIn, double *solOut)
{
  double s = 1.0;
  if (rank == 0) {
    double m = 0.0;
    for (int i = 0; i < n; i++) {
      double v = std::fabs(useRuiz ? dr[i] * rhsIn[i] : rhsIn[i]);
      if (v > m) m = v;
    }
    s = (m > 0.0 && std::isfinite(m)) ? m : 1.0;
    double inv = 1.0 / s;
    for (int i = 0; i < n; i++)
      rhsF[i] = (float)((useRuiz ? dr[i] * rhsIn[i] : rhsIn[i]) * inv);
  }
  double t0 = MPI_Wtime();
  int res = floatSolve(n);
  tTrsvSum += MPI_Wtime() - t0;
  if (res < 0)
    return res;
  if (rank == 0)
    for (int i = 0; i < n; i++)
      solOut[i] = s * (useRuiz ? dc[i] : 1.0) * (double)rhsF[i];
  return 0;
}

void
LadrunoMumpsMixed::residual(MPI_Comm comm, int sym, int n, int nnz,
			    const int *rowA, const int *colA, const double *A,
			    const double *B, const double *X)
{
  if (rank == 0)
    for (int i = 0; i < n; i++) xw[i] = X[i];
  MPI_Bcast(xw, n, MPI_DOUBLE, 0, comm);
  for (int i = 0; i < n; i++) yw[i] = 0.0;
  // local triplets, 0-based; duplicates (and the same entry held by several
  // ranks) add up, exactly as MUMPS assembles them. Symmetric storage holds
  // one triangle: mirror the off-diagonal entries.
  for (int k = 0; k < nnz; k++) {
    int i = rowA[k], j = colA[k];
    yw[i] += A[k] * xw[j];
    if (sym != 0 && i != j)
      yw[j] += A[k] * xw[i];
  }
  MPI_Reduce(yw, rbuf, n, MPI_DOUBLE, MPI_SUM, 0, comm);
  if (rank == 0)
    for (int i = 0; i < n; i++) rbuf[i] = B[i] - rbuf[i];
}

// ---------------------------------------------------------------------------
// WP-260g: the assembled |A| for omega's denominator.
//
// MumpsParallelSOE holds each (row, col) at most once per rank, but an entry
// coupling two partition-boundary equations can be held by several ranks, and
// MUMPS sums the copies. Summing |copy| instead of |sum of copies| makes
// (|A||x|)_i too large wherever the copies cancel, and omega too small --
// optimistic, the wrong direction for a guard. An entry two ranks share has
// both of its equations touched by both ranks, so every triplet whose row OR
// column is touched by one rank only is exclusive and exact as it stands. The
// rest are merged on rank 0: (row, col) once per pattern, values once per
// factorization (A changes only when the SOE refactors), the sum's |.| used
// at every omega evaluation.
void
LadrunoMumpsMixed::setupSharedEntries(MPI_Comm comm, int n, int nnz,
				      const int *rowA, const int *colA)
{
  std::vector<int> touch((size_t)(n > 0 ? n : 1), 0);
  for (int k = 0; k < nnz; k++) {
    touch[rowA[k]] = 1;
    touch[colA[k]] = 1;
  }
  MPI_Allreduce(MPI_IN_PLACE, touch.data(), n, MPI_INT, MPI_SUM, comm);

  excl.assign((size_t)(nnz > 0 ? nnz : 1), 1);
  sharedK.clear();
  for (int k = 0; k < nnz; k++)
    if (touch[rowA[k]] > 1 && touch[colA[k]] > 1) {
      excl[k] = 0;
      sharedK.push_back(k);
    }
  freeVec(touch);

  int cnt = (int)sharedK.size();
  shCounts.assign((size_t)nproc, 0);
  shDispls.assign((size_t)nproc, 0);
  MPI_Gather(&cnt, 1, MPI_INT, shCounts.data(), 1, MPI_INT, 0, comm);
  int total = 0;
  if (rank == 0)
    for (int p = 0; p < nproc; p++) { shDispls[p] = total; total += shCounts[p]; }

  // (row, col) of the candidates, two Gathervs
  std::vector<int> sendI((size_t)(cnt > 0 ? cnt : 1)), sendJ((size_t)(cnt > 0 ? cnt : 1));
  for (int t = 0; t < cnt; t++) { sendI[t] = rowA[sharedK[t]]; sendJ[t] = colA[sharedK[t]]; }
  std::vector<int> allI, allJ;
  if (rank == 0) { allI.resize((size_t)(total > 0 ? total : 1)); allJ.resize((size_t)(total > 0 ? total : 1)); }
  MPI_Gatherv(sendI.data(), cnt, MPI_INT, rank == 0 ? allI.data() : 0,
	      shCounts.data(), shDispls.data(), MPI_INT, 0, comm);
  MPI_Gatherv(sendJ.data(), cnt, MPI_INT, rank == 0 ? allJ.data() : 0,
	      shCounts.data(), shDispls.data(), MPI_INT, 0, comm);

  freeVec(shMap); freeVec(shRow); freeVec(shCol); freeVec(shAbs);
  if (rank == 0 && total > 0) {
    std::vector<long long> key((size_t)total);
    std::vector<int> order((size_t)total);
    for (int t = 0; t < total; t++) {
      key[t] = (long long)allI[t] * (long long)n + (long long)allJ[t];
      order[t] = t;
    }
    std::sort(order.begin(), order.end(),
	      [&key](int a, int b) { return key[a] < key[b]; });
    shMap.resize((size_t)total);
    int u = -1;
    long long last = -1;
    for (int t = 0; t < total; t++) {
      int p = order[t];
      if (u < 0 || key[p] != last) {
	u++;
	last = key[p];
	shRow.push_back(allI[p]);
	shCol.push_back(allJ[p]);
      }
      shMap[p] = u;
    }
    shAbs.assign(shRow.size(), 0.0);
  }
  shSend.resize((size_t)(cnt > 0 ? cnt : 1));
  if (rank == 0) shRecv.resize((size_t)(total > 0 ? total : 1));
  sharedReady = true;
}

void
LadrunoMumpsMixed::gatherSharedValues(MPI_Comm comm, const double *A)
{
  int cnt = (int)sharedK.size();
  for (int t = 0; t < cnt; t++) shSend[t] = A[sharedK[t]];
  MPI_Gatherv(shSend.data(), cnt, MPI_DOUBLE, rank == 0 ? shRecv.data() : 0,
	      shCounts.data(), shDispls.data(), MPI_DOUBLE, 0, comm);
  if (rank == 0) {
    std::fill(shAbs.begin(), shAbs.end(), 0.0);
    for (size_t t = 0; t < shMap.size(); t++)
      shAbs[shMap[t]] += shRecv[t];
    for (size_t u = 0; u < shAbs.size(); u++)
      shAbs[u] = std::fabs(shAbs[u]);
  }
}

double
LadrunoMumpsMixed::residualAndOmega(MPI_Comm comm, int sym, int n, int nnz,
				    const int *rowA, const int *colA, const double *A,
				    const double *B, const double *X, double &etaOut)
{
  double t0 = MPI_Wtime();
  fused.assign(2 * (size_t)n, 0.0);
  if (rank == 0) {
    fusedOut.resize(2 * (size_t)n);
    memcpy(xw, X, (size_t)n * sizeof(double));
  }
  MPI_Bcast(xw, n, MPI_DOUBLE, 0, comm);

  double *ax = fused.data();
  double *abx = fused.data() + n;
  for (int k = 0; k < nnz; k++) {
    int i = rowA[k], j = colA[k];
    double a = A[k];
    ax[i] += a * xw[j];
    if (excl[k]) abx[i] += std::fabs(a) * std::fabs(xw[j]);
    if (sym != 0 && i != j) {
      ax[j] += a * xw[i];
      if (excl[k]) abx[j] += std::fabs(a) * std::fabs(xw[i]);
    }
  }
  MPI_Reduce(fused.data(), rank == 0 ? fusedOut.data() : 0, 2 * n, MPI_DOUBLE,
	     MPI_SUM, 0, comm);

  double res[2] = { 0.0, 0.0 };   // omega, eta
  if (rank == 0) {
    const double *axs = fusedOut.data();
    double *abxs = fusedOut.data() + n;
    for (size_t u = 0; u < shRow.size(); u++) {
      int i = shRow[u], j = shCol[u];
      abxs[i] += shAbs[u] * std::fabs(xw[j]);
      if (sym != 0 && i != j)
	abxs[j] += shAbs[u] * std::fabs(xw[i]);
    }
    const double inf = std::numeric_limits<double>::infinity();
    double omega = 0.0, rmax = 0.0, bmax = 0.0;
    bool bad = false;
    for (int i = 0; i < n; i++) {
      double ri = B[i] - axs[i];
      rbuf[i] = ri;
      double si = abxs[i] + std::fabs(B[i]);
      if (!std::isfinite(ri) || !std::isfinite(si) || !std::isfinite(X[i])) {
	bad = true;
	continue;
      }
      double ar = std::fabs(ri);
      if (ar > rmax) rmax = ar;
      if (std::fabs(B[i]) > bmax) bmax = std::fabs(B[i]);
      // Oettli-Prager convention: 0/0 = 0, nonzero/0 = inf
      double wi = (si > 0.0) ? ar / si : (ar > 0.0 ? inf : 0.0);
      if (wi > omega) omega = wi;
    }
    res[0] = bad ? inf : omega;
    res[1] = bad ? inf : ((bmax > 0.0) ? rmax / bmax : rmax);
  }
  // every rank branches on omega: give them all rank 0's value
  MPI_Bcast(res, 2, MPI_DOUBLE, 0, comm);
  etaOut = res[1];
  tOmegaSum += MPI_Wtime() - t0;
  return res[0];
}

// ---------------------------------------------------------------------------
// WP-260g: distributed restarted GMRES-IR.

void
LadrunoMumpsMixed::allSum(MPI_Comm comm, double *v, int count)
{
  double tmp[512];
  std::vector<double> big;
  double *out = tmp;
  if (count > 512) { big.resize((size_t)count); out = big.data(); }
  MPI_Reduce(v, out, count, MPI_DOUBLE, MPI_SUM, 0, comm);
  if (rank == 0) memcpy(v, out, (size_t)count * sizeof(double));
  MPI_Bcast(v, count, MPI_DOUBLE, 0, comm);
}

void
LadrunoMumpsMixed::setupBlocks(MPI_Comm comm, int n)
{
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nproc);
  blkCounts.assign((size_t)nproc, 0);
  blkDispls.assign((size_t)nproc, 0);
  int off = 0;
  for (int p = 0; p < nproc; p++) {
    blkCounts[p] = n / nproc + ((p < n % nproc) ? 1 : 0);
    blkDispls[p] = off;
    off += blkCounts[p];
  }
  blkLo = blkDispls[rank];
  blkN = blkCounts[rank];
}

// One GMRES(m) cycle, right-preconditioned by the float factor:
// A M^{-1} u = r, d = M^{-1} V y (Z keeps M^{-1} v_j so no extra solve at the
// end). Orthogonalisation is classical Gram-Schmidt applied twice (CGS2), so
// each sweep costs one reduction of j+1 numbers; CGS2 is as orthogonal as
// MGS to working precision (Giraud, Langou, Rozloznik 2005). The small
// Hessenberg/Givens part is replicated: every value it reads came out of
// allSum() with identical bits on every rank.
int
LadrunoMumpsMixed::gmresCycle(MPI_Comm comm, int sym, int n, int nnz,
			      const int *rowA, const int *colA, const double *A,
			      double *X, bool useRuiz, int m, double relTol,
			      int &itersOut)
{
  itersOut = 0;
  const size_t bn = (size_t)(blkN > 0 ? blkN : 1);
  V.resize((size_t)(m + 1) * bn);
  Z.resize((size_t)m * bn);
  wLoc.resize(bn);
  if (rank == 0) { fullV.resize((size_t)n); fullZ.resize((size_t)n); }
  std::vector<double> H((size_t)(m + 1) * (size_t)m, 0.0), cs((size_t)m), sn((size_t)m),
    g((size_t)(m + 1), 0.0), h((size_t)(m + 1));
  auto Hij = [&H, m](int i, int j) -> double & { return H[(size_t)j * (size_t)(m + 1) + (size_t)i]; };

  // v_0 = r / ||r||
  MPI_Scatterv(rank == 0 ? rbuf : 0, blkCounts.data(), blkDispls.data(), MPI_DOUBLE,
	       V.data(), blkN, MPI_DOUBLE, 0, comm);
  double beta = 0.0;
  for (int r = 0; r < blkN; r++) beta += V[r] * V[r];
  allSum(comm, &beta, 1);
  beta = std::sqrt(beta);
  if (!std::isfinite(beta)) { fallbackReason = "gmres_nonfinite_residual"; return LADRUNO_MIXED_NEED_FP64; }
  if (beta == 0.0) return 0;
  for (int r = 0; r < blkN; r++) V[r] /= beta;
  g[0] = beta;

  int k = 0;
  for (int j = 0; j < m; j++) {
    double *vj = V.data() + (size_t)j * bn;
    double *zj = Z.data() + (size_t)j * bn;
    // z_j = M^{-1} v_j (the float solve takes its RHS on rank 0)
    MPI_Gatherv(vj, blkN, MPI_DOUBLE, rank == 0 ? fullV.data() : 0,
		blkCounts.data(), blkDispls.data(), MPI_DOUBLE, 0, comm);
    if (applyPrecond(n, useRuiz, rank == 0 ? fullV.data() : 0,
		     rank == 0 ? fullZ.data() : 0) < 0) {
      fallbackReason = "smumps_solve_error_in_gmres";
      return LADRUNO_MIXED_NEED_FP64;
    }
    itersOut++;
    // w = A z_j: z_j to every rank, local triplets, reduce-scatter to blocks
    if (rank == 0) memcpy(xw, fullZ.data(), (size_t)n * sizeof(double));
    MPI_Bcast(xw, n, MPI_DOUBLE, 0, comm);
    memcpy(zj, xw + blkLo, (size_t)blkN * sizeof(double));
    memset(yw, 0, (size_t)n * sizeof(double));
    for (int q = 0; q < nnz; q++) {
      int i = rowA[q], c = colA[q];
      yw[i] += A[q] * xw[c];
      if (sym != 0 && i != c)
	yw[c] += A[q] * xw[i];
    }
    MPI_Reduce_scatter(yw, wLoc.data(), blkCounts.data(), MPI_DOUBLE, MPI_SUM, comm);

    // CGS2 against v_0..v_j
    for (int i = 0; i <= j; i++) h[i] = 0.0;
    for (int pass = 0; pass < 2; pass++) {
      std::vector<double> d((size_t)(j + 1), 0.0);
      for (int i = 0; i <= j; i++) {
	const double *vi = V.data() + (size_t)i * bn;
	double s = 0.0;
	for (int r = 0; r < blkN; r++) s += vi[r] * wLoc[r];
	d[i] = s;
      }
      allSum(comm, d.data(), j + 1);
      for (int i = 0; i <= j; i++) {
	const double *vi = V.data() + (size_t)i * bn;
	for (int r = 0; r < blkN; r++) wLoc[r] -= d[i] * vi[r];
	h[i] += d[i];
      }
    }
    double hn = 0.0;
    for (int r = 0; r < blkN; r++) hn += wLoc[r] * wLoc[r];
    allSum(comm, &hn, 1);
    hn = std::sqrt(hn);

    for (int i = 0; i <= j; i++) Hij(i, j) = h[i];
    Hij(j + 1, j) = hn;
    for (int i = 0; i < j; i++) {           // previous rotations
      double a = Hij(i, j), b = Hij(i + 1, j);
      Hij(i, j)     =  cs[i] * a + sn[i] * b;
      Hij(i + 1, j) = -sn[i] * a + cs[i] * b;
    }
    double a = Hij(j, j), b = Hij(j + 1, j);
    double den = std::hypot(a, b);
    if (!(den > 0.0) || !std::isfinite(den)) {
      fallbackReason = "gmres_breakdown";
      return LADRUNO_MIXED_NEED_FP64;
    }
    cs[j] = a / den;
    sn[j] = b / den;
    Hij(j, j) = den;
    Hij(j + 1, j) = 0.0;
    g[j + 1] = -sn[j] * g[j];
    g[j]     =  cs[j] * g[j];
    k = j + 1;
    double rho = std::fabs(g[j + 1]);
    if (!std::isfinite(rho)) {
      fallbackReason = "gmres_nonfinite";
      return LADRUNO_MIXED_NEED_FP64;
    }
    // all inputs carry identical bits on every rank; rank 0 decides anyway
    int stop = (rho <= relTol * beta || hn <= 1.0e-14 * beta) ? 1 : 0;
    MPI_Bcast(&stop, 1, MPI_INT, 0, comm);
    if (stop || j + 1 == m)
      break;
    double *vn = V.data() + (size_t)(j + 1) * bn;
    for (int r = 0; r < blkN; r++) vn[r] = wLoc[r] / hn;
  }

  // y = R^{-1} g (k x k upper triangle), computed on rank 0 and broadcast
  ycoef.assign((size_t)(k > 0 ? k : 1), 0.0);
  if (rank == 0)
    for (int i = k - 1; i >= 0; i--) {
      double s = g[i];
      for (int j = i + 1; j < k; j++) s -= Hij(i, j) * ycoef[j];
      ycoef[i] = s / Hij(i, i);
    }
  MPI_Bcast(ycoef.data(), k, MPI_DOUBLE, 0, comm);

  // d = Z y, gathered to rank 0 and added to X
  for (int r = 0; r < blkN; r++) wLoc[r] = 0.0;
  for (int j = 0; j < k; j++) {
    const double *zj = Z.data() + (size_t)j * bn;
    for (int r = 0; r < blkN; r++) wLoc[r] += ycoef[j] * zj[r];
  }
  MPI_Gatherv(wLoc.data(), blkN, MPI_DOUBLE, rank == 0 ? fullV.data() : 0,
	      blkCounts.data(), blkDispls.data(), MPI_DOUBLE, 0, comm);
  if (rank == 0)
    for (int i = 0; i < n; i++) X[i] += fullV[i];
  return 0;
}

// Restarted GMRES-IR: each restart recomputes the true residual b - A x and
// omega in double, so the stopping test is the guard itself, not a GMRES
// residual estimate. The inner relative tolerance asks for ten times the
// residual reduction the guard needs (omega scales with the residual for a
// fixed x), at least 1e-2 and at most 1e-10.
int
LadrunoMumpsMixed::gmresIR(MPI_Comm comm, int sym, int n, int nnz,
			   const int *rowA, const int *colA, const double *A,
			   const double *B, double *X, const LadrunoMumpsControls &c,
			   double omega0, double &omegaOut)
{
  double t0 = MPI_Wtime();
  nGuardTrips++;
  int m = c.gmresRestart;
  if (m < 1) m = 1;
  if (m > 200) m = 200;
  double omega = omega0;
  omegaOut = omega0;
  for (int s = 0; s < kIRSteps; s++) {
    double relTol = 0.1 * c.omegaGuard / omega;
    if (relTol > 1.0e-2) relTol = 1.0e-2;
    if (relTol < 1.0e-10) relTol = 1.0e-10;
    int iters = 0;
    int rc = gmresCycle(comm, sym, n, nnz, rowA, colA, A, X, c.useRuiz != 0, m, relTol, iters);
    nIRSteps++;
    nGmresIters += iters;
    if (rc < 0) {
      tGmresSum += MPI_Wtime() - t0;
      return rc;
    }
    double eta = 0.0;
    omega = residualAndOmega(comm, sym, n, nnz, rowA, colA, A, B, X, eta);
    omegaOut = omega;
    if (!std::isfinite(omega)) {
      fallbackReason = "nonfinite_omega_after_gmres";
      tGmresSum += MPI_Wtime() - t0;
      return LADRUNO_MIXED_NEED_FP64;
    }
    if (omega <= c.omegaGuard) {
      tGmresSum += MPI_Wtime() - t0;
      return 0;
    }
  }
  fallbackReason = "omega_above_guard_after_gmres_ir";
  tGmresSum += MPI_Wtime() - t0;
  return LADRUNO_MIXED_NEED_FP64;
}

void
LadrunoMumpsMixed::recordOmega(double omegaK0)
{
  if (rank != 0) return;
  nOmega++;
  if (omegaK0 > maxOmegaK0) maxOmegaK0 = omegaK0;
  int b = 0;
  if (omegaK0 > 0.0) {
    double x = (std::log10(omegaK0) - (double)kHistLo) * 10.0;
    b = (x < 0.0) ? 0 : (x >= (double)kHistBins ? kHistBins - 1 : (int)x);
  }
  omegaHist[b]++;
}

void
LadrunoMumpsMixed::printSummary(void)
{
  if (summaryPrinted || nOmega == 0)
    return;            // never ran in gmres mode: the WP-194 output is unchanged
  summaryPrinted = true;
  if (rank != 0)
    return;
  double median = 0.0;
  long half = (nOmega + 1) / 2, cum = 0;
  for (int b = 0; b < kHistBins; b++) {
    cum += omegaHist[b];
    if (cum >= half) {
      median = std::pow(10.0, (double)kHistLo + (b + 0.5) / 10.0);
      break;
    }
  }
  // OPS_Stream has no long/size_t overload (P1 printed n_omega_samples blank): cast to int
  opserr << "MUMPS mixed summary (WP-260g, rank 0):\n";
  opserr << "  n_smumps_fac                 = " << (int)nFac << "\n";
  opserr << "  n_smumps_solve               = " << (int)nSolve << "\n";
  opserr << "  n_ruiz                       = " << (int)nRuiz << "\n";
  opserr << "  n_omega_samples              = " << (int)nOmega << "\n";
  opserr << "  n_guard_trips                = " << (int)nGuardTrips << "\n";
  opserr << "  n_gmres_ir_steps             = " << (int)nIRSteps << "\n";
  opserr << "  n_gmres_iterations           = " << (int)nGmresIters << "\n";
  opserr << "  n_accepted                   = " << (int)nAccepted << "\n";
  opserr << "  max_omega_k0                 = " << maxOmegaK0 << "\n";
  opserr << "  median_omega_k0 (0.1 decade) = " << median << "\n";
  opserr << "  max_omega_accepted           = " << maxOmegaFinal << "\n";
  opserr << "  t_pre_factor_wait_sum s (r0) = " << tPreFactorWaitSum << "\n";
  opserr << "  t_factor_pure_sum s (r0)     = " << tFactorPureSum << "\n";
  opserr << "  t_ruiz_sum s (r0)            = " << tRuizSum << "\n";
  opserr << "  t_smumps_trsv_sum s (r0)     = " << tTrsvSum << "\n";
  opserr << "  t_omega_sum s (r0)           = " << tOmegaSum << "\n";
  opserr << "  t_gmres_sum s (r0)           = " << tGmresSum << "\n";
  if (nSolveSum > 0)
    opserr << "MUMPS solve tail: t_solve s (rank 0, n) = " << tSolveSum << ", " << nSolveSum << "\n";
}

int
LadrunoMumpsMixed::solve(MPI_Comm comm, int sym, int n, int nnz, const int *rowA,
			 const int *colA, const double *A, const double *B, double *X,
			 bool &factored, const LadrunoMumpsControls &c)
{
  int res = 0;
  bool stats = (c.printStats != 0);
  const bool gm = (c.gmresMode != 0);
  const bool ruiz = gm && (c.useRuiz != 0);
  const int FP64 = LADRUNO_MIXED_NEED_FP64;
  fallbackReason = "";

  if (!init) {
    if ((res = initialize(comm, sym, c)) < 0) {
      if (gm) { fallbackReason = "smumps_initialization_error"; return FP64; }
      return res;
    }
    needsAnalysis = true;
  }
  setControls(c);

  if (rhsSize < n || wSize < n) {
    delete [] rhsF; delete [] xw; delete [] yw; delete [] rbuf;
    int m = (n > 0) ? n : 1;
    rhsF = new float[m]; xw = new double[m]; yw = new double[m]; rbuf = new double[m];
    rhsSize = wSize = m;
  }

  bool converted = false;
  double tRuizThis = 0.0;

  // ---- analysis (once per sparsity pattern)
  if (needsAnalysis) {
    buildOneBased(nnz, rowA, colA);
    if (ruiz) {
      double t0 = MPI_Wtime();
      computeRuiz(comm, sym, n, nnz, rowA, colA, A);
      tRuizThis = MPI_Wtime() - t0;
      tRuizSum += tRuizThis;
    }
    if (convert(nnz, rowA, colA, A, ruiz, comm) < 0) {
      if (gm) { fallbackReason = "float_overflow_or_nan"; return FP64; }
      if (rank == 0)
	opserr << "WARNING MumpsParallelSolver -precision single: a matrix entry is NaN or "
	       << "exceeds the single-precision range (|a| > " << (double)FLT_MAX
	       << "); not factored. Use the default double precision for this model.\n";
      return -1;
    }
    converted = true;
    sid.n = n;
    sid.nz_loc = nnz;
    sid.irn_loc = irn1.empty() ? 0 : irn1.data();
    sid.jcn_loc = jcn1.empty() ? 0 : jcn1.data();
    sid.a_loc = aF;
    sid.job = 1;
    double t0 = stats ? MPI_Wtime() : 0.0;
    smumps_c(&sid);
    if (stats) tAnalysis = MPI_Wtime() - t0;
    if ((res = report("analysis")) < 0) {
      if (gm) { fallbackReason = "smumps_analysis_error"; return FP64; }
      return res;
    }
    if (gm) {
      setupSharedEntries(comm, n, nnz, rowA, colA);
      setupBlocks(comm, n);
    }
    needsAnalysis = false;
    factored = false;
  }

  // ---- factorization in single precision (the kept factor under WP-188 reuse)
  if (!factored) {
    double tPreWait = 0.0;
    if (gm && stats) {               // WP-260g/P1: the wait for the slowest rank's
      double tb = MPI_Wtime();       // assembly, separated from the factorization
      MPI_Barrier(comm);
      tPreWait = MPI_Wtime() - tb;
      tPreFactorWaitSum += tPreWait;
    }
    if (!converted) {
      if (ruiz) {
	double t0 = MPI_Wtime();
	computeRuiz(comm, sym, n, nnz, rowA, colA, A);
	tRuizThis = MPI_Wtime() - t0;
	tRuizSum += tRuizThis;
      }
      if (convert(nnz, rowA, colA, A, ruiz, comm) < 0) {
	if (gm) { fallbackReason = "float_overflow_or_nan"; return FP64; }
	if (rank == 0)
	  opserr << "WARNING MumpsParallelSolver -precision single: a matrix entry is NaN or "
		 << "exceeds the single-precision range (|a| > " << (double)FLT_MAX
		 << "); not factored. Use the default double precision for this model.\n";
	return -1;
      }
    }
    sid.n = n;
    sid.nz_loc = nnz;
    sid.irn_loc = irn1.empty() ? 0 : irn1.data();
    sid.jcn_loc = jcn1.empty() ? 0 : jcn1.data();
    sid.a_loc = aF;
    sid.job = 2;
    if (gm && stats) MPI_Barrier(comm);
    double t0 = MPI_Wtime();
    smumps_c(&sid);
    double tFactor = MPI_Wtime() - t0;
    if ((res = report("factorization")) < 0) {
      if (gm) { fallbackReason = "smumps_factorization_error"; return FP64; }
      return res;
    }
    factored = true;
    firstSolveAfterFactor = true;
    nFac++;
    tFactorPureSum += tFactor;
    if (gm)
      gatherSharedValues(comm, A);

    if (stats) {
      // legacy block: identical text and reductions to WP-194; the WP-260g
      // block adds the barrier-separated wait/pure split and Ruiz, as P1 did
      double loc[6] = { tAnalysis, gm ? tPreWait + tRuizThis + tFactor : tFactor, tSolveSum,
			tPreWait, tFactor, tRuizThis };
      double gmax[6];
      MPI_Allreduce(loc, gmax, gm ? 6 : 3, MPI_DOUBLE, MPI_MAX, comm);
      double gmin[2] = { tPreWait, tFactor };
      if (gm)
	MPI_Allreduce(MPI_IN_PLACE, gmin, 2, MPI_DOUBLE, MPI_MIN, comm);
      int nSolves = nSolveSum;
      bool hadAnalysis = (gmax[0] >= 0.0);
      tAnalysis = -1.0; tSolveSum = 0.0; nSolveSum = 0;
      if (rank == 0) {
	double fEntries = (double)sid.infog[8];
	if (fEntries < 0) fEntries = -fEntries * 1.0e6;
	opserr << "MUMPS stats: n=" << sid.n << " BLR(ICNTL35)=" << c.icntl35;
	if (c.icntl35 != 0)
	  opserr << " eps(CNTL7)=" << c.cntl7;
	opserr << "\n";
	// own line, so the header above keeps the exact text that existing log
	// parsers match with anchored regexes
	if (gm) {
	  opserr << "  precision           = single (SMUMPS factor, double residual), refine gmres, ruiz "
		 << (ruiz ? "on" : "off") << ", omega guard " << c.omegaGuard
		 << ", restart " << c.gmresRestart << "\n";
	  opserr << "  SMUMPS version      = " << sid.version_number << "\n";
	} else
	  opserr << "  precision           = single (SMUMPS factor, double residual), refine "
		 << refine << "\n";
	opserr << "  factor entries INFOG(9)   = " << fEntries << "\n";
	opserr << "  factor MB/proc INFOG(21)  = " << sid.infog[20] << "  (max over procs)\n";
	opserr << "  factor MB tot  INFOG(22)  = " << sid.infog[21] << "  (sum over procs)\n";
	opserr << "  elim flops     RINFOG(3)  = " << sid.rinfog[2] << "\n";
	if (c.icntl35 != 0) {
	  opserr << "  BLR RINFOG(14)            = " << sid.rinfog[13] << "\n";
	  opserr << "  BLR RINFOG(15)            = " << sid.rinfog[14] << "\n";
	}
	if (hadAnalysis)
	  opserr << "  t_analysis s (max)  = " << gmax[0] << "\n";
	if (gm) {
	  opserr << "  t_pre_factor_wait s (min/max/r0) = " << gmin[0] << " / " << gmax[3]
		 << " / " << tPreWait << "\n";
	  opserr << "  t_ruiz s (max)      = " << gmax[5] << "\n";
	  opserr << "  t_factor_pure s (min/max/r0)     = " << gmin[1] << " / " << gmax[4]
		 << " / " << tFactor << "\n";
	}
	opserr << "  t_factor s (max)    = " << gmax[1] << "\n";
	opserr << "  t_solve s (max, n)  = " << gmax[2] << ", " << nSolves << "\n";
      }
    }
  }

  double tS0 = stats ? MPI_Wtime() : 0.0;

  if (gm) {
    // ---- WP-260g: k = 0, omega, one guard, GMRES-IR, or FP64
    if (applyPrecond(n, ruiz, B, X) < 0) {
      fallbackReason = "smumps_solve_error";
      return FP64;
    }
    nSolve++;
    double eta = 0.0;
    double omega0 = residualAndOmega(comm, sym, n, nnz, rowA, colA, A, B, X, eta);
    double omegaF = omega0;
    lastOmegaVal = omega0;
    if (!std::isfinite(omega0)) {
      recordOmega(omega0);
      fallbackReason = "nonfinite_omega";
      return FP64;
    }
    recordOmega(omega0);
    bool tripped = (omega0 > c.omegaGuard);
    long it0 = nGmresIters, ir0 = nIRSteps;
    if (tripped) {
      int rc = gmresIR(comm, sym, n, nnz, rowA, colA, A, B, X, c, omega0, omegaF);
      lastOmegaVal = omegaF;
      if (stats && rank == 0)
	opserr << "  mixed: omega guard tripped, solve " << (int)nSolve
	       << ": omega k0 = " << omega0 << ", after GMRES-IR = " << omegaF
	       << " (IR steps " << (int)(nIRSteps - ir0) << ", GMRES iterations "
	       << (int)(nGmresIters - it0) << "), "
	       << (rc < 0 ? "-> FP64" : "accepted") << "\n";
      if (rc < 0)
	return FP64;
    }
    nAccepted++;
    if (omegaF > maxOmegaFinal) maxOmegaFinal = omegaF;
    if (stats && firstSolveAfterFactor && rank == 0)
      opserr << "  mixed: omega k0 = " << omega0 << " final = " << omegaF
	     << " eta k0 = " << eta << "\n";
  } else {
    // ---- WP-194 classical path, unchanged: scaled float RHS through the float
    // factor, double correction. Scaling by ||b||_inf keeps the float RHS clear
    // of overflow/underflow.
    double s = 1.0;
    if (rank == 0) {
      s = infNorm(B, n);
      if (!(s > 0.0) || !std::isfinite(s)) s = 1.0;
      for (int i = 0; i < n; i++) rhsF[i] = (float)(B[i] / s);
    }
    if ((res = floatSolve(n)) < 0)
      return res;
    if (rank == 0)
      for (int i = 0; i < n; i++) X[i] = s * (double)rhsF[i];

    // residual history, only on the first solve after a factorization and only
    // with -stats (it costs an extra matvec + reduction per line)
    bool history = stats && firstSolveAfterFactor;
    double bnorm = (rank == 0) ? infNorm(B, n) : 0.0;
    if (bnorm == 0.0) bnorm = 1.0;
    if (history) {
      residual(comm, sym, n, nnz, rowA, colA, A, B, X);
      if (rank == 0)
	opserr << "  mixed: ||b-Ax||inf/||b||inf  step 0 = " << infNorm(rbuf, n) / bnorm << "\n";
    }

    // ---- -refine k: classical mixed-precision iterative refinement
    for (int it = 1; it <= refine; it++) {
      if (!history)                 // with history the residual is already in rbuf
	residual(comm, sym, n, nnz, rowA, colA, A, B, X);
      double rs = 1.0;
      if (rank == 0) {
	rs = infNorm(rbuf, n);
	if (!(rs > 0.0) || !std::isfinite(rs)) rs = 1.0;
	for (int i = 0; i < n; i++) rhsF[i] = (float)(rbuf[i] / rs);
      }
      if ((res = floatSolve(n)) < 0)
	return res;
      if (rank == 0)
	for (int i = 0; i < n; i++) X[i] += rs * (double)rhsF[i];
      if (history) {
	residual(comm, sym, n, nnz, rowA, colA, A, B, X);
	if (rank == 0)
	  opserr << "  mixed: ||b-Ax||inf/||b||inf  step " << it << " = "
		 << infNorm(rbuf, n) / bnorm << "\n";
      }
    }
  }
  firstSolveAfterFactor = false;

  if (stats) {
    tSolveSum += MPI_Wtime() - tS0;
    nSolveSum++;
  }
  return 0;
}

#endif // _LADRUNO_SMUMPS
