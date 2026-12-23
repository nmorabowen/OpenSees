/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** ****************************************************************** */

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

// Written: nmb (UANDES), 05/2026
//
// See CriticalTimeStep.h. Shared per-element critical-time-step eigensolve for
// the explicit Noh-Bathe integrators (hoisted out of ExplicitBathe.cpp).

#include <CriticalTimeStep.h>
#include <LadrunoMassLumping.h>
#include <AnalysisModel.h>
#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>
#include <Node.h>
#include <ID.h>
#include <Matrix.h>
#include <Vector.h>
#include <OPS_Globals.h>

// Ladruno (ADR-73 P3): overlay-aware undrained pencil — the porous overlay
// contributes a per-element additive stiffness dK_e = Q_e S_e^-1 Q_e^T so the
// eigensolve prices the DISCRETE undrained pencil, not the (optimistic)
// drained skeleton (E7.4: drained advisory is ~sqrt(1+Kf/(n*M_oed)) low on
// soft soils). Discovery is the P2 driver idiom (classTag scan, once/call).
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <LadrunoPorousOverlay.h>
#include <LadrunoAEMExplicitCFL.h>
#include <LadrunoAEMInterface2D.h>
#include <LadrunoAEMInterface3D.h>
#include <classTags.h>
#include <unordered_map>
#include <vector>

#include <cmath>
#include <limits>

#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
#include <mpi.h>
#endif

// LAPACK: general (DGGEV) and symmetric-definite expert (DSYGVX) generalized
// eigensolvers. The Windows OpenSees LAPACK exports uppercase, no-underscore
// names; the unix reference build exports lowercase, trailing-underscore names.
//
// NOTE (Ladruno): we use DSYGVX (the expert/range driver), NOT the simpler
// DSYGV. The bundled OTHER/LAPACK reference library shipped with this fork (the
// one the Unix/Ubuntu Zone-A build statically links) provides dsygvx.f but does
// NOT provide dsygv.f, so calling dsygv_ produces an "undefined reference"
// link error on Linux even though MKL resolves DSYGV on Windows. DSYGVX is
// already used (and proven to link) by SymmGeneralizedEigenSolver.cpp. With
// RANGE='I' and IL=IU=N it returns just the single largest eigenvalue, which is
// exactly what the critical-time-step estimate needs.
#ifdef _WIN32
extern "C" int DGGEV(char *JOBVL, char *JOBVR, int *N, double *A, int *LDA,
                     double *B, int *LDB, double *ALPHAR, double *ALPHAI,
                     double *BETA, double *VL, int *LDVL, double *VR,
                     int *LDVR, double *WORK, int *LWORK, int *INFO);
extern "C" int DSYGVX(int *ITYPE, char *JOBZ, char *RANGE, char *UPLO,
                      int *N, double *A, int *LDA, double *B, int *LDB,
                      double *VL, double *VU, int *IL, int *IU,
                      double *ABSTOL, int *M, double *W, double *Z,
                      int *LDZ, double *WORK, int *LWORK, int *IWORK,
                      int *IFAIL, int *INFO);
#define LAPACK_DGGEV DGGEV
#define LAPACK_DSYGVX DSYGVX
#else
extern "C" int dggev_(char *JOBVL, char *JOBVR, int *N, double *A, int *LDA,
                      double *B, int *LDB, double *ALPHAR, double *ALPHAI,
                      double *BETA, double *VL, int *LDVL, double *VR,
                      int *LDVR, double *WORK, int *LWORK, int *INFO);
extern "C" int dsygvx_(int *ITYPE, char *JOBZ, char *RANGE, char *UPLO,
                       int *N, double *A, int *LDA, double *B, int *LDB,
                       double *VL, double *VU, int *IL, int *IU,
                       double *ABSTOL, int *M, double *W, double *Z,
                       int *LDZ, double *WORK, int *LWORK, int *IWORK,
                       int *IFAIL, int *INFO);
#define LAPACK_DGGEV dggev_
#define LAPACK_DSYGVX dsygvx_
#endif

// Largest generalized eigenvalue lambda_max of  K v = lambda M v, with M the
// diagonal (lumped) mass already packed column-major in M_data (only the
// diagonal is non-zero) and K packed column-major in K_data. Returns < 0 on
// failure. Tries DSYGVX (symmetric-definite, ~2x cheaper, no complex-eigenvalue
// fragility), requesting only the single largest eigenvalue; on failure (M not
// positive definite) falls back to DGGEV with a relative-beta threshold to
// discard near-singular eigenpairs.
static double maxGeneralizedEigenvalue(int n, double *K_data, double *M_data)
{
    // Ladruno (Round 20 P1): drop completely decoupled passenger DOFs where
    // M(i,i) == 0 and both row i and column i of K are identically zero (e.g.
    // rotational DOFs on a Truss hosted on 3-DOF/6-DOF AEM nodes). Removing
    // 0*v_i = lambda*0*v_i rows/columns is algebraically exact, prevents
    // singular-pencil breakdown in DGGEV, and unlocks the faster/exact DSYGVX
    // path whenever the active subblock has positive diagonal mass.
    std::vector<int> activeIdx;
    activeIdx.reserve(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        bool keep = (M_data[i * n + i] != 0.0);
        if (!keep) {
            for (int j = 0; j < n; ++j) {
                if (K_data[j * n + i] != 0.0 || K_data[i * n + j] != 0.0) {
                    keep = true;
                    break;
                }
            }
        }
        if (keep) {
            activeIdx.push_back(i);
        }
    }
    const int nAct = static_cast<int>(activeIdx.size());
    if (nAct == 0)
        return -1.0;

    std::vector<double> kSubBuf, mSubBuf;
    double *K_use = K_data;
    double *M_use = M_data;
    int nUse = n;
    if (nAct < n) {
        kSubBuf.assign(static_cast<size_t>(nAct * nAct), 0.0);
        mSubBuf.assign(static_cast<size_t>(nAct * nAct), 0.0);
        for (int cj = 0; cj < nAct; ++cj) {
            const int j = activeIdx[static_cast<size_t>(cj)];
            for (int ci = 0; ci < nAct; ++ci) {
                const int i = activeIdx[static_cast<size_t>(ci)];
                kSubBuf[static_cast<size_t>(cj * nAct + ci)] = K_data[j * n + i];
                mSubBuf[static_cast<size_t>(cj * nAct + ci)] = M_data[j * n + i];
            }
        }
        K_use = kSubBuf.data();
        M_use = mSubBuf.data();
        nUse = nAct;
    }

    // --- attempt 1: DSYGVX (needs M positive definite) --------------------
    // DSYGVX overwrites its A/B arguments, so work on copies; K_use/M_use
    // stay intact for the DGGEV fallback. With RANGE='I' and IL=IU=nUse we ask
    // only for the largest of the nUse ascending eigenvalues.
    bool mPositive = true;
    bool anyPositive = false;
    for (int i = 0; i < nUse; ++i) {
        const double mii = M_use[i * nUse + i];
        if (mii <= 0.0) mPositive = false;
        if (mii > 0.0)  anyPositive = true;
    }
    // Ladruno (WP-260b / ADR-67 P1.2'): massless / non-positive-mass short-circuit.
    // For exact zero mass (e.g. zeroLength interface/contact springs), M has no
    // inertia so DGGEV yields beta == 0 for every eigenpair and returns -1 (G-BYTE).
    // If all mdiag <= 0 with some negative (e.g. row-sum lumping) and an indefinite
    // tangent K, DGGEV could previously return a spurious positive eigenvalue; skipping
    // an element with no positive lumped inertia is intentional (all callers treat <= 0
    // as skip).
    if (!anyPositive)
        return -1.0;

    if (mPositive) {
        double *A = new double[nUse * nUse];
        double *B = new double[nUse * nUse];
        double *w = new double[nUse];        // found eigenvalues (need w[0] only)
        double *z = new double[nUse];        // eigenvectors not requested (jobz='N')
        int    *iwork = new int[5 * nUse];
        int    *ifail = new int[nUse];
        for (int k = 0; k < nUse * nUse; ++k) { A[k] = K_use[k]; B[k] = M_use[k]; }

        int itype = 1;      // A x = lambda B x
        char jobz = 'N';    // eigenvalues only
        char range = 'I';   // eigenvalues selected by index
        char uplo = 'U';
        int lda = nUse, ldb = nUse, ldz = nUse;
        int il = nUse, iu = nUse; // largest eigenvalue only (1-based, ascending)
        double vl = 0.0, vu = 0.0;  // unused when range = 'I'
        double abstol = 0.0;        // use default tolerance
        int m = 0, info = 0;

        int lwork = -1; double wkopt = 0.0;
        LAPACK_DSYGVX(&itype, &jobz, &range, &uplo, &nUse, A, &lda, B, &ldb,
                      &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz,
                      &wkopt, &lwork, iwork, ifail, &info);
        lwork = (info == 0) ? (int)wkopt : (8 * nUse);
        if (lwork < 8 * nUse) lwork = 8 * nUse;
        double *work = new double[lwork];
        LAPACK_DSYGVX(&itype, &jobz, &range, &uplo, &nUse, A, &lda, B, &ldb,
                      &vl, &vu, &il, &iu, &abstol, &m, w, z, &ldz,
                      work, &lwork, iwork, ifail, &info);

        double lambdaMax = -1.0;
        if (info == 0 && m >= 1) {
            // the single requested (largest) eigenvalue lands in w[0]; the
            // eigenvalues of a real symmetric-definite pencil are real.
            lambdaMax = w[0];
        }

        delete[] A; delete[] B; delete[] w; delete[] z;
        delete[] iwork; delete[] ifail; delete[] work;
        if (info == 0 && m >= 1)
            return lambdaMax;
        // else: B was not positive definite after all -> fall through to DGGEV.
    }

    // --- attempt 2: DGGEV (general, robust to indefinite/singular M) ------
    double *A = new double[nUse * nUse];
    double *B = new double[nUse * nUse];
    for (int k = 0; k < nUse * nUse; ++k) { A[k] = K_use[k]; B[k] = M_use[k]; }

    double *alphar = new double[nUse];
    double *alphai = new double[nUse];
    double *beta   = new double[nUse];
    double *vl = nullptr, *vr = nullptr;
    char jobvl = 'N', jobvr = 'N';
    int lda = nUse, ldb = nUse, info = 0;

    int lwork = -1; double wkopt = 0.0;
    LAPACK_DGGEV(&jobvl, &jobvr, &nUse, A, &lda, B, &ldb,
                 alphar, alphai, beta, vl, &lda, vr, &ldb, &wkopt, &lwork, &info);
    lwork = (info == 0) ? (int)wkopt : (8 * nUse);
    if (lwork < 1) lwork = 1;
    double *work = new double[lwork];
    LAPACK_DGGEV(&jobvl, &jobvr, &nUse, A, &lda, B, &ldb,
                 alphar, alphai, beta, vl, &lda, vr, &ldb, work, &lwork, &info);

    double lambdaMax = -1.0;
    if (info == 0) {
        // Relative-beta threshold: a tiny beta means a near-infinite (spurious)
        // eigenvalue from a massless mode. Reject pairs whose |beta| is small
        // relative to the largest |beta| seen, rather than only exactly zero.
        double betaMax = 0.0;
        for (int i = 0; i < nUse; ++i)
            if (std::abs(beta[i]) > betaMax) betaMax = std::abs(beta[i]);
        const double betaTol = 1.0e-12 * betaMax;

        for (int i = 0; i < nUse; ++i) {
            if (std::abs(beta[i]) > betaTol) {
                // A genuinely COMPLEX eigenpair cannot come from the symmetric K/M
                // pencil — it is numerical garbage from the general driver on a
                // near-defective pencil. Skip it instead of treating its real part
                // as omega^2 (review 2026-07-01).
                if (std::abs(alphai[i]) > 1.0e-8 * std::abs(alphar[i]))
                    continue;
                double lambda = alphar[i] / beta[i];
                if (lambda > lambdaMax) lambdaMax = lambda;
            }
        }
    }

    delete[] A; delete[] B;
    delete[] alphar; delete[] alphai; delete[] beta; delete[] work;
    return lambdaMax;
}

// ---- per-element kernel (extracted so the selective mass-scaling integrator
//      reuses the exact same D8-safe lump + eigensolve, ADR 36) -------------

void lumpElementMass(Element *ele, const Matrix &M, CTSLumping lumping,
                     double *mdiag)
{
    int n = M.noRows();
    if (n <= 0) return;

    if (lumping == CTSLumping::Diagonal) {
        // diagonal-of-consistent mass: M_ii (strictly positive, dimensionally
        // consistent for rotational DOFs).
        for (int i = 0; i < n; ++i)
            mdiag[i] = M(i, i);
    } else if (lumping == CTSLumping::HRZ) {
        // Hinton-Rock-Zienkiewicz mass-conserving lump (ADR 35). Build dofDir
        // from the element node layout: the first ndm DOFs of each node are
        // translational (dir 0..ndm-1), the rest rotational (-1). The element
        // mass M is ordered node-by-node, so dofDir lines up by construction.
        ID dofDir(n);
        Node **nodes = ele->getNodePtrs();
        int numNodes = ele->getNumExternalNodes();
        int pos = 0;
        bool built = (nodes != 0);
        for (int a = 0; a < numNodes && built && pos < n; ++a) {
            Node *nd = nodes[a];
            if (nd == 0) { built = false; break; }
            // per-node spatial dim: the first ndmA DOFs of THIS node are
            // translational (handles mixed-dimension assemblies); the rest
            // (rotations, drilling, pressure) are tagged -1. Assumes the
            // element mass is node-major and translational-first per node.
            int ndmA = nd->getCrds().Size();
            int ndfN = nd->getNumberDOF();
            for (int k = 0; k < ndfN && pos < n; ++k, ++pos)
                dofDir(pos) = (k < ndmA) ? k : -1;
        }
        if (built && pos == n) {
            int rc = Ladruno::hrzLump(M, dofDir, mdiag, n);
            if (rc != Ladruno::HRZ_OK)
                opserr << "WARNING CriticalTimeStep - element " << ele->getTag()
                       << ": HRZ lump fell back to diagonal-of-consistent\n";
        } else {
            // could not infer DOF layout (mixed-ndf / coupling element): fall
            // back to diagonal-of-consistent and warn (ADR 35 risk note).
            opserr << "WARNING CriticalTimeStep - element " << ele->getTag()
                   << ": -lump hrz could not tag DOFs, using diagonal\n";
            for (int i = 0; i < n; ++i) mdiag[i] = M(i, i);
        }
    } else {
        // row-sum lumping: sum of each row onto the diagonal.
        for (int i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int j = 0; j < n; ++j)
                sum += M(i, j);
            mdiag[i] = sum;
        }
    }
}

double elementLambdaMax(Element *ele, bool useTangent,
                        const double *mdiag, int n,
                        const Matrix *Kadd,
                        const unsigned char *fixedDofs)
{
    // Ladruno (WP-260b / ADR-67 P1.2'): non-positive-mass short-circuit BEFORE
    // fetching K or allocating LAPACK buffers (G-BYTE -1.0 for exact zero mass;
    // intentionally skips all-non-positive mdiag where indefinite K + negative mdiag
    // could previously produce a spurious positive DGGEV eigenpair).
    bool anyPositive = false;
    for (int i = 0; i < n; ++i) {
        if (fixedDofs != 0 && fixedDofs[i] != 0) continue;
        if (mdiag[i] > 0.0) { anyPositive = true; break; }
    }
    if (!anyPositive)
        return -1.0;

    const Matrix &K = useTangent ? ele->getTangentStiff() : ele->getInitialStiff();
    if (K.noRows() != n) return -1.0;
    // Ladruno (ADR-73 P3): additive augmentation must match the pencil size;
    // callers pre-check and advise — this is the last-line guard.
    if (Kadd != 0 && (Kadd->noRows() != n || Kadd->noCols() != n))
        Kadd = 0;

    // pack column-major for LAPACK (zeroing any SP-fixed rows/columns when
    // fixedDofs is provided so zero-mass fixed far nodes do not condense out
    // the free-DOF stiffness, Round 21 R21-1).
    double *K_data = new double[n * n];
    double *M_data = new double[n * n];
    for (int j = 0; j < n; ++j) {
        const bool jFixed = (fixedDofs != 0 && fixedDofs[j] != 0);
        for (int i = 0; i < n; ++i) {
            const bool iFixed = (fixedDofs != 0 && fixedDofs[i] != 0);
            if (iFixed || jFixed) {
                K_data[j * n + i] = 0.0;
                M_data[j * n + i] = 0.0;
            } else {
                K_data[j * n + i] = K(i, j) + (Kadd ? (*Kadd)(i, j) : 0.0);
                M_data[j * n + i] = (i == j) ? mdiag[i] : 0.0;
            }
        }
    }

    double lambdaMax = maxGeneralizedEigenvalue(n, K_data, M_data);

    delete[] K_data;
    delete[] M_data;
    return lambdaMax;
}

double elementCriticalDt(Element *ele, bool useTangent,
                         const double *mdiag, int n,
                         const Matrix *Kadd,
                         const unsigned char *fixedDofs)
{
    // self-reported bound takes precedence over the eigensolve (mirrors the
    // self-report stage in computeCriticalTimeStep: an element may carry a
    // stability limit its per-element K v = lambda M v pencil cannot express,
    // e.g. a bipenalty coupling whose host DOFs slave out -> lambda_max ~ 0).
    // Ladruno (ADR-73 P3): the self-report wins UNCORRECTED even when Kadd is
    // supplied (a self-reporting element owns its bound; overlay correction of
    // self-reports is out of scope — computeCriticalTimeStep advises once).
    double selfDt = ele->getExplicitCriticalTimeStep();
    if (selfDt > 0.0)
        return selfDt;
    double lambdaMax = elementLambdaMax(ele, useTangent, mdiag, n, Kadd, fixedDofs);
    if (lambdaMax > 0.0)
        return 2.0 / std::sqrt(lambdaMax);
    return -1.0;
}

CTSResult computeCriticalTimeStep(AnalysisModel *theModel,
                                  bool useTangent,
                                  CTSLumping lumping)
{
    CTSResult r;
    r.damped_dt      = std::numeric_limits<double>::infinity();
    r.undamped_dt    = std::numeric_limits<double>::infinity();
    r.damped_tag     = -1;
    r.undamped_tag   = -1;
    r.n_contributing = 0;
    r.n_scanned      = 0;
    r.overlayAugmented     = false;
    r.governing_drained_dt = std::numeric_limits<double>::infinity();
    r.explicitFluid        = false;
    r.fluid_diffusion_dt   = std::numeric_limits<double>::infinity();
    r.aemCflConflict       = false;

    if (theModel == 0) return r;
    Domain *theDomain = theModel->getDomainPtr();
    if (theDomain == 0) return r;

    // --- Ladruno (ADR-73 P3): collect porous overlays once per call ----------
    // (the P2 driver idiom: classTag scan of the load patterns). An empty list
    // keeps the no-overlay path BIT-identical to pre-P3.
    std::vector<LadrunoPorousOverlay*> overlays;
    {
        LoadPatternIter &lps = theDomain->getLoadPatterns();
        LoadPattern *lp;
        while ((lp = lps()) != 0)
            if (lp->getClassTag() == PATTERN_TAG_LadrunoPorousOverlay)
                overlays.push_back(static_cast<LadrunoPorousOverlay*>(lp));
    }
    static bool augSizeMismatchWarned = false;  // one-time advisory latches
    static bool augSelfReportWarned   = false;

    // Snapshot element pointers before iterating so elements whose
    // getExplicitCriticalTimeStep() queries theDomain->getElements() cannot
    // reset Domain's shared SingleDomEleIter mid-loop. If any Mode-A AEM
    // interfaces are present, build the per-node active stiffness-element degree
    // map ONCE in O(N_elem) (ADR 310 D1 / Round 19 P1) and fold both true
    // undamped_dt and Rayleigh-damped damped_dt (Round 19 m1).
    std::vector<Element*> elemList;
    elemList.reserve(static_cast<size_t>(theDomain->getNumElements()));
    bool hasAemIfaces = false;
    {
        Element *e;
        ElementIter &elements = theDomain->getElements();
        while ((e = elements()) != 0) {
            elemList.push_back(e);
            const int ct = e->getClassTag();
            if (ct == ELE_TAG_LadrunoAEMInterface2D ||
                ct == ELE_TAG_LadrunoAEMInterface3D) {
                hasAemIfaces = true;
            }
        }
    }
    std::unordered_map<int, LadrunoAEMExplicitCFL::NodeMassDegreeInfo> aemNodeInfo;
    std::unordered_map<int, unsigned int> fixedMaskByNode;
    if (hasAemIfaces) {
        LadrunoAEMExplicitCFL::buildNodeMassDegreeMap(
            elemList, aemNodeInfo,
            [lumping](Element *e, const Matrix &M, double *mdiag) {
                lumpElementMass(e, M, lumping, mdiag);
            });
        int badNode = -1, badBody = -1, badDof = -1, badMaster = -1;
        if (LadrunoAEMExplicitCFL::findRigidBodySlaveAemConflict(
                aemNodeInfo, badNode, badBody)) {
            opserr << "ERROR CriticalTimeStep: active Mode-A AEM interface shares node "
                   << badNode << " with slave-mode LadrunoRigidBody #" << badBody
                   << ". Slave-mode LadrunoRigidBody moves block mass to a private internal "
                      "CoM node and is unsupported with Mode-A AEM interfaces; put mass "
                      "directly on the block node (or use S1-2a -blockNode mode once available).\n";
            r.aemCflConflict = true;
        } else if (LadrunoAEMExplicitCFL::findZeroMassMpSlaveConflict(
                       theDomain, aemNodeInfo, badNode, badDof, badMaster)) {
            opserr << "ERROR CriticalTimeStep: active stiffness element in AEM model touches "
                      "zero-mass MP-constrained slave node " << badNode
                   << " (DOF " << (badDof + 1) << ", retained master node " << badMaster
                   << "). Dropping a zero-mass MP slave holds it still, whereas a tied node "
                      "moves with its master and loads the master's unbudgeted inertia (R23-1); "
                      "assign mass to the slave node/element or attach directly to the master.\n";
            r.aemCflConflict = true;
        } else {
            LadrunoAEMExplicitCFL::buildFixedDofMaskMap(theDomain, fixedMaskByNode);
        }
    }

    for (size_t ei = 0; !r.aemCflConflict && ei < elemList.size(); ++ei) {
        Element *ele = elemList[ei];
        const int eleCt = ele->getClassTag();
        if (hasAemIfaces &&
            (eleCt == ELE_TAG_LadrunoAEMInterface2D ||
             eleCt == ELE_TAG_LadrunoAEMInterface3D)) {
            LadrunoAEMExplicitCFL::InterfaceCFLBounds bounds;
            if (eleCt == ELE_TAG_LadrunoAEMInterface2D) {
                bounds = static_cast<LadrunoAEMInterface2D*>(ele)
                             ->computeExplicitCriticalTimeStepWithDegreeMap(aemNodeInfo);
            } else {
                bounds = static_cast<LadrunoAEMInterface3D*>(ele)
                             ->computeExplicitCriticalTimeStepWithDegreeMap(aemNodeInfo);
            }
            r.n_scanned++;
            if (bounds.dampedDt > 0.0) {
                r.n_contributing++;
                const double uDt = (bounds.undampedDt > 0.0) ? bounds.undampedDt : bounds.dampedDt;
                if (uDt < r.undamped_dt) {
                    r.undamped_dt = uDt;
                    r.undamped_tag = ele->getTag();
                    r.governing_drained_dt = uDt;
                }
                if (bounds.dampedDt < r.damped_dt) {
                    r.damped_dt = bounds.dampedDt;
                    r.damped_tag = ele->getTag();
                }
            }
            continue;
        }
        // --- Ladruno (ADR 20 §10.6.1): element self-reported critical step --------
        // An element may carry an explicit stability bound that its per-element
        // K v = λ M v pencil cannot express — e.g. a bipenalty coupling whose host
        // DOFs are massless in the per-element problem (they slave out the
        // constraint → λ_max=0, so the eigensolve below would miss it). A
        // non-negative self-report governs this element directly: fold it into the
        // running minima and skip the eigensolve. The reporting element owns a clean
        // bound (it refuses Rayleigh damping), so damped and undamped coincide.
        double selfDt = ele->getExplicitCriticalTimeStep();
        if (selfDt > 0.0) {
            if (hasAemIfaces) {
                selfDt *= LadrunoAEMExplicitCFL::selfReportMassScaleOnSharedNodes(
                    ele, aemNodeInfo);
            }
            // Ladruno (ADR-73 P3): a self-reported bound bypasses the
            // eigensolve, so it cannot receive the overlay augmentation —
            // advise once instead of silently trusting a drained bound.
            if (!augSelfReportWarned)
                for (size_t ov = 0; ov < overlays.size(); ov++)
                    if (overlays[ov]->ownsElement(ele->getTag())) {
                        augSelfReportWarned = true;
                        opserr << "CriticalTimeStep - NOTE element " << ele->getTag()
                               << " self-reports its critical step AND is owned by "
                                  "porous overlay " << overlays[ov]->getTag()
                               << ": the self-reported bound is NOT overlay-"
                                  "corrected (drained) - it may be optimistic "
                                  "under the undrained pencil. (printed once)\n";
                        break;
                    }
            r.n_scanned++;
            r.n_contributing++;
            if (selfDt < r.undamped_dt) {
                r.undamped_dt = selfDt; r.undamped_tag = ele->getTag();
                // self-reports are never augmented: drained == reported.
                r.governing_drained_dt = selfDt;
            }
            if (selfDt < r.damped_dt)   { r.damped_dt   = selfDt; r.damped_tag   = ele->getTag(); }
            continue;
        }

        // --- mass first, copied to a diagonal vector ----------------------
        // Read and lump the mass BEFORE fetching the stiffness: getMass() and
        // getInitialStiff()/getTangentStiff() may both return a reference to the
        // SAME shared static matrix, so holding both at once aliases (D8).
        // --- mass first, lumped to a diagonal vector (D8: copy M fully before
        //     the stiffness is fetched). Both steps now go through the shared
        //     per-element kernel (lumpElementMass + elementLambdaMax) so the
        //     selective mass-scaling integrator lumps/eigensolves identically.
        const Matrix &M = ele->getMass();
        int n = M.noRows();
        if (n == 0) { r.n_scanned++; continue; }

        double *mdiag = new double[n];
        lumpElementMass(ele, M, lumping, mdiag);
        // Ladruno (ADR 310 D1 / Round 20 P1 / Round 21 R21-1 / Round 22 R22-1):
        // when Mode-A AEM interfaces are present, allocate exact total mass
        // M_node + M_elem across all incident active stiffness elements (no
        // double-spending), and drop every DOF whose budgeted mass is zero as
        // well as SP-fixed DOFs so massless far nodes (fix, load-pattern sp,
        // equalDOF, rigidLink) do not condense out stiffness.
        std::vector<unsigned char> fixedDofsBuf;
        const unsigned char *fixedDofsPtr = 0;
        if (hasAemIfaces) {
            LadrunoAEMExplicitCFL::budgetNonAemElementMass(
                ele, mdiag, n, aemNodeInfo);
            if (LadrunoAEMExplicitCFL::fillElementDropDofMask(
                    ele, mdiag, n, fixedMaskByNode, fixedDofsBuf)) {
                fixedDofsPtr = fixedDofsBuf.data();
            }
        }

        // --- Ladruno (ADR-73 P3): fold in the overlay undrained augmentation.
        // dK_e is state-independent, so it applies to BOTH the useTangent and
        // initial-stiffness pencils. Overlapping overlays (⟨A-13⟩) sum. A
        // size mismatch (exotic ndf layout) advises once and skips — the
        // drained pencil is then reported for that element, never a silently
        // wrong augmented one.
        Matrix Kaug;
        bool augmented = false;
        for (size_t ov = 0; ov < overlays.size(); ov++) {
            Matrix Kadd;
            if (!overlays[ov]->getUndrainedAugmentation(ele->getTag(), Kadd))
                continue;
            if (Kadd.noRows() != n) {
                if (!augSizeMismatchWarned) {
                    augSizeMismatchWarned = true;
                    opserr << "CriticalTimeStep - NOTE overlay "
                           << overlays[ov]->getTag() << " augmentation for element "
                           << ele->getTag() << " is " << Kadd.noRows()
                           << "x" << Kadd.noRows() << " but the element pencil is "
                           << n << "x" << n << " (non-first-ndm DOF layout?): "
                              "augmentation SKIPPED for such elements - their "
                              "reported pencil stays DRAINED (optimistic). "
                              "(printed once)\n";
                }
                continue;
            }
            if (!augmented) { Kaug = Kadd; augmented = true; }
            else              Kaug += Kadd;
        }

        double lambdaMax = elementLambdaMax(ele, useTangent, mdiag, n,
                                            augmented ? &Kaug : 0,
                                            fixedDofsPtr);
        // drained (skeleton-only) pencil of the SAME element, for the report's
        // undrained-vs-drained line (only when this element was augmented —
        // otherwise its drained value IS lambdaMax).
        double lambdaDrained = augmented
            ? elementLambdaMax(ele, useTangent, mdiag, n, 0, fixedDofsPtr)
            : lambdaMax;

        delete[] mdiag;
        r.n_scanned++;
        if (augmented) r.overlayAugmented = true;

        if (lambdaMax > 0.0) {
            double w_max = std::sqrt(lambdaMax);

            // betaK here is the TOTAL stiffness-proportional coefficient
            // (betaK + betaKinit + betaKcomm) — see stiffnessRayleighBeta.
            Vector coefs = ele->getRayleighDampingFactors();
            double alphaM = coefs(0);
            double betaK  = stiffnessRayleighBeta(ele);
            double xi = 0.5 * (alphaM / w_max + betaK * w_max);

            double undamped_dt = 2.0 / w_max;
            double damped_dt   = 2.0 / w_max * (std::sqrt(1.0 + xi * xi) - xi);

            r.n_contributing++;
            if (damped_dt < r.damped_dt) {
                r.damped_dt  = damped_dt;
                r.damped_tag = ele->getTag();
            }
            if (undamped_dt < r.undamped_dt) {
                r.undamped_dt  = undamped_dt;
                r.undamped_tag = ele->getTag();
                // Ladruno (ADR-73 P3): remember the governing element's
                // drained value so reports can print both + the factor.
                r.governing_drained_dt = (lambdaDrained > 0.0)
                    ? 2.0 / std::sqrt(lambdaDrained)
                    : std::numeric_limits<double>::infinity();
            }
        }
    }

    // --- Ladruno (ADR-73 P3b §3b.3): dual-CFL fold for the EXPLICIT fluid
    // lane. FU_EXPLICIT overlays report the forward-Euler diffusion bound
    // Δt_diff = h_min²/(2·ndm·c_v,max) (−1 when not applicable); min-fold it
    // into BOTH damped_dt and undamped_dt so the returned advisory is honest
    // even if diffusion ever governs (absurd k̄ — realistic slack is ~7e3×,
    // E7.4). Governing TAGS stay the solid element's; the integrator report
    // prints the diffusion line separately.
    for (size_t ov = 0; ov < overlays.size(); ov++) {
        double dtDiff = overlays[ov]->explicitFluidDiffusionDt();
        if (dtDiff > 0.0) {
            r.explicitFluid = true;
            if (dtDiff < r.fluid_diffusion_dt) r.fluid_diffusion_dt = dtDiff;
        }
    }
    if (r.explicitFluid) {
        if (r.fluid_diffusion_dt < r.damped_dt)   r.damped_dt   = r.fluid_diffusion_dt;
        if (r.fluid_diffusion_dt < r.undamped_dt) r.undamped_dt = r.fluid_diffusion_dt;
    }

    // --- parallel: governing step is the global minimum over all ranks ----
    // (ADR item 7). The element tags stay rank-local; only the scalar limits are
    // reduced. No-op in the sequential build.
#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
    {
        double local[2] = { r.damped_dt, r.undamped_dt };
        double global[2] = { local[0], local[1] };
        MPI_Allreduce(local, global, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        // if our local value is no longer the governing one, the tag we hold is
        // not the global critical element -> mark it unknown to avoid lying.
        if (global[0] != r.damped_dt)   r.damped_tag   = -1;
        if (global[1] != r.undamped_dt) r.undamped_tag = -1;
        // Ladruno (ADR-73 P3): the drained twin of the governing element is
        // rank-local knowledge; if the governing element lives elsewhere, mark
        // it unknown (never report another element's drained value). The
        // augmented FLAG is global (any rank augmenting makes the reported
        // pencil overlay-aware).
        if (global[1] != r.undamped_dt)
            r.governing_drained_dt = std::numeric_limits<double>::infinity();
        int augLocal = r.overlayAugmented ? 1 : 0, augGlobal = augLocal;
        MPI_Allreduce(&augLocal, &augGlobal, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        r.overlayAugmented = (augGlobal != 0);
        // Ladruno (ADR-73 P3b): dual-CFL advisory — min-reduce the diffusion
        // bound, OR-reduce the flag (any rank's FU_EXPLICIT overlay makes the
        // reported advisory fluid-aware). damped/undamped were folded locally
        // BEFORE the min-reduce above, so the global mins already honor it.
        double fdLocal = r.fluid_diffusion_dt, fdGlobal = fdLocal;
        MPI_Allreduce(&fdLocal, &fdGlobal, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        r.fluid_diffusion_dt = fdGlobal;
        int efLocal = r.explicitFluid ? 1 : 0, efGlobal = efLocal;
        MPI_Allreduce(&efLocal, &efGlobal, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        r.explicitFluid = (efGlobal != 0);
        int cflLocal = r.aemCflConflict ? 1 : 0, cflGlobal = cflLocal;
        MPI_Allreduce(&cflLocal, &cflGlobal, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        r.aemCflConflict = (cflGlobal != 0);
        if (r.aemCflConflict) {
            r.damped_dt   = std::numeric_limits<double>::infinity();
            r.undamped_dt = std::numeric_limits<double>::infinity();
            r.damped_tag  = -1;
            r.undamped_tag = -1;
        } else {
            r.damped_dt   = global[0];
            r.undamped_dt = global[1];
        }
    }
#endif

    return r;
}

// Total stiffness-proportional Rayleigh coefficient (see CriticalTimeStep.h):
// betaK + betaKinit + betaKcomm, each slot clamped at 0 before summing. All
// three slots damp through a stiffness-like matrix, so they shrink the explicit
// stable step identically; the damped estimate and the SMS sizing must see the
// sum, not coefs(1) alone.
double stiffnessRayleighBeta(Element *ele)
{
    const Vector &coefs = ele->getRayleighDampingFactors();  // (aM, bK, bK0, bKc)
    double beta = 0.0;
    if (coefs(1) > 0.0) beta += coefs(1);
    if (coefs(2) > 0.0) beta += coefs(2);
    if (coefs(3) > 0.0) beta += coefs(3);
    return beta;
}

// NaN-safe finiteness scan (see CriticalTimeStep.h): the divergence circuit
// breakers must NOT use Vector::pNorm(0), whose max-compare silently skips NaN.
bool vectorIsFinite(const Vector &v)
{
    for (int i = 0; i < v.Size(); i++)
        if (!std::isfinite(v(i)))
            return false;
    return true;
}
