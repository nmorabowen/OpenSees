// Standalone C++17 verification & 3D OpenMP scaling benchmark for LadrunoMPMMatrixFree.h
// (WP-298: matrix-free Newton-Krylov implicit MPM). Zero OpenSees dependency!
//
// Compile locally or on esmeralda:
//   g++ -O3 -fopenmp -std=c++17 -I SRC/domain/pattern/ladrunoMPM -I SRC/element/solidTransformation tests/mpm_matrixfree_core_check.cpp -o mpm_mf_check
// Run unit gates:
//   ./mpm_mf_check
// Run 24-core 3D scaling benchmark on esmeralda:
//   OMP_NUM_THREADS=24 ./mpm_mf_check --bench3d

#include "LadrunoMPMCore.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using namespace ladruno_mpm;

namespace {

// Thread-safe isotropic linear elastic MaterialPoints (2D plane strain or 3D)
class ElasticMats : public MaterialPoints {
 public:
  int nd;
  double E, nu, G, K, lam, M;
  ElasticMats(int ndm_, double E_, double nu_)
    : nd(ndm_), E(E_), nu(nu_),
      G(E_ / (2.0 * (1.0 + nu_))),
      K(E_ / (3.0 * (1.0 - 2.0 * nu_))),
      lam(E_ * nu_ / ((1.0 + nu_) * (1.0 - 2.0 * nu_))),
      M(E_ * (1.0 - nu_) / ((1.0 + nu_) * (1.0 - 2.0 * nu_))) {}

  int setTrialStrain(int, const double *e, double *s) override
  {
    if (nd == 2) {
      const double tr = e[0] + e[1];
      s[0] = lam * tr + 2.0 * G * e[0];
      s[1] = lam * tr + 2.0 * G * e[1];
      s[2] = G * e[2];
    } else {
      const double tr = e[0] + e[1] + e[2];
      s[0] = lam * tr + 2.0 * G * e[0];
      s[1] = lam * tr + 2.0 * G * e[1];
      s[2] = lam * tr + 2.0 * G * e[2];
      s[3] = G * e[3];
      s[4] = G * e[4];
      s[5] = G * e[5];
    }
    return 0;
  }
  int commitState(int) override { return 0; }
  int revertToLastCommit(int) override { return 0; }
  int pendingRefusals() override { return 0; }
  double normalModulus(int) override { return M; }
  void elasticDiagonalModuli(int, double C[6]) override
  {
    if (nd == 2) { C[0] = M; C[1] = M; C[2] = G; }
    else         { C[0] = C[1] = C[2] = M; C[3] = C[4] = C[5] = G; }
  }
  bool getInitialTangent(int, double *D) const override
  {
    const int nv = (nd == 3) ? 6 : 3;
    std::memset(D, 0, (size_t)nv * nv * sizeof(double));
    if (nd == 2) {
      D[0] = M; D[1] = lam;
      D[3] = lam; D[4] = M;
      D[8] = G;
    } else {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) D[6 * i + j] = (i == j) ? M : lam;
      D[6 * 3 + 3] = G; D[6 * 4 + 4] = G; D[6 * 5 + 5] = G;
    }
    return true;
  }
  bool getTangent(int p, double *D) const override { return getInitialTangent(p, D); }
  bool threadSafe() const override { return true; }
};

// Thread-safe Non-Associated Drucker-Prager MaterialPoints (2D plane strain & 3D,
// phi != psi -> NONSYMMETRIC tangent, stateless per-particle trial + commit!).
class NonAssocDPMats : public MaterialPoints {
 public:
  int nd, N;
  double E, nu, G, K, M, alphaF, alphaG, kF;
  std::vector<double> epCommit;  // 6 tensor components per particle [xx,yy,zz,xy,yz,zx]
  std::vector<double> epTrial;
  std::vector<double> tanTrial;  // consistent algorithmic tangent cached per particle (nv*nv)
  mutable int linearized = 0;    // how often the tangents were read: once per Newton iterate, and before the first

  NonAssocDPMats(int ndm_, int nP, double E_, double nu_, double c_, double phiDeg, double psiDeg)
    : nd(ndm_), N(nP), E(E_), nu(nu_),
      G(E_ / (2.0 * (1.0 + nu_))),
      K(E_ / (3.0 * (1.0 - 2.0 * nu_))),
      M(E_ * (1.0 - nu_) / ((1.0 + nu_) * (1.0 - 2.0 * nu_))),
      epCommit((size_t)nP * 6, 0.0), epTrial((size_t)nP * 6, 0.0),
      tanTrial((size_t)nP * (ndm_ == 3 ? 36 : 9), 0.0)
  {
    const double pi = 3.14159265358979323846;
    const double sp = std::sin(phiDeg * pi / 180.0);
    const double cp = std::cos(phiDeg * pi / 180.0);
    const double ss = std::sin(psiDeg * pi / 180.0);
    const double r3 = std::sqrt(3.0);
    alphaF = 2.0 * sp / (r3 * (3.0 - sp));
    alphaG = 2.0 * ss / (r3 * (3.0 - ss));
    kF     = 6.0 * c_ * cp / (r3 * (3.0 - sp));
    const int nv = (nd == 3) ? 6 : 3;
    for (int p = 0; p < nP; p++) fillElasticTangent(&tanTrial[(size_t)p * nv * nv]);
  }

  void fillElasticTangent(double *D) const
  {
    const int nv = (nd == 3) ? 6 : 3;
    const double lam = K - (2.0 / 3.0) * G;
    std::memset(D, 0, (size_t)nv * nv * sizeof(double));
    if (nd == 2) {
      D[0] = M; D[1] = lam; D[3] = lam; D[4] = M; D[8] = G;
    } else {
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) D[6 * i + j] = (i == j) ? M : lam;
      D[21] = G; D[28] = G; D[35] = G;
    }
  }

  int setTrialStrain(int p, const double *e, double *sig) override
  {
    const double *ep = &epCommit[(size_t)p * 6];
    double ee[6];
    if (nd == 2) {
      ee[0] = e[0] - ep[0];
      ee[1] = e[1] - ep[1];
      ee[2] = 0.0  - ep[2];
      ee[3] = 0.5 * e[2] - ep[3];
      ee[4] = 0.0;
      ee[5] = 0.0;
    } else {
      ee[0] = e[0] - ep[0];
      ee[1] = e[1] - ep[1];
      ee[2] = e[2] - ep[2];
      ee[3] = 0.5 * e[3] - ep[3];
      ee[4] = 0.5 * e[4] - ep[4];
      ee[5] = 0.5 * e[5] - ep[5];
    }
    const double tr = ee[0] + ee[1] + ee[2];
    const double I1tr = 3.0 * K * tr;
    double s[6];
    s[0] = 2.0 * G * (ee[0] - tr / 3.0);
    s[1] = 2.0 * G * (ee[1] - tr / 3.0);
    s[2] = 2.0 * G * (ee[2] - tr / 3.0);
    s[3] = 2.0 * G * ee[3];
    s[4] = 2.0 * G * ee[4];
    s[5] = 2.0 * G * ee[5];

    const double J2 = 0.5 * (s[0]*s[0] + s[1]*s[1] + s[2]*s[2] + 2.0*(s[3]*s[3] + s[4]*s[4] + s[5]*s[5]));
    const double rho = std::sqrt(J2 + 1e-30);
    const double fTr = rho + alphaF * I1tr - kF;

    double ratio = 1.0, I1new = I1tr;
    if (fTr > 0.0) {
      const double dlam = fTr / (G + 9.0 * K * alphaF * alphaG);
      if (rho >= G * dlam) {
        ratio = 1.0 - (G * dlam) / rho;
        I1new = I1tr - 9.0 * K * alphaG * dlam;
      } else {
        ratio = 0.0;
        I1new = (alphaF > 1e-12) ? (kF / alphaF) : I1tr;
      }
    }
    const double pNew = I1new / 3.0;
    if (nd == 2) {
      sig[0] = pNew + s[0] * ratio;
      sig[1] = pNew + s[1] * ratio;
      sig[2] = s[3] * ratio;
    } else {
      sig[0] = pNew + s[0] * ratio;
      sig[1] = pNew + s[1] * ratio;
      sig[2] = pNew + s[2] * ratio;
      sig[3] = s[3] * ratio;
      sig[4] = s[4] * ratio;
      sig[5] = s[5] * ratio;
    }
    double *ept = &epTrial[(size_t)p * 6];
    const double depVol3 = (I1tr - I1new) / (9.0 * K);
    const double facDev = (1.0 - ratio) / (2.0 * G);
    for (int k = 0; k < 3; k++) ept[k] = ep[k] + depVol3 + facDev * s[k];
    for (int k = 3; k < 6; k++) ept[k] = ep[k] + facDev * s[k];

    // Exact consistent algorithmic tangent d(sig)/d(e_voigt)
    const int nv = (nd == 3) ? 6 : 3;
    double *Dp = &tanTrial[(size_t)p * nv * nv];
    if (fTr <= 0.0) {
      fillElasticTangent(Dp);
    } else {
      const double denom = G + 9.0 * K * alphaF * alphaG;
      const double dlam = fTr / denom;
      if (rho >= G * dlam) {
        double drho[6] = {G*s[0]/rho, G*s[1]/rho, G*s[2]/rho, G*s[3]/rho, G*s[4]/rho, G*s[5]/rho};
        double ddlam[6];
        for (int c = 0; c < 6; c++) ddlam[c] = (drho[c] + (c < 3 ? 3.0 * K * alphaF : 0.0)) / denom;
        double dratio[6];
        for (int c = 0; c < 6; c++)
          dratio[c] = -(G * ddlam[c] * rho - G * dlam * drho[c]) / (rho * rho);
        double D6[36] = {0};
        for (int r = 0; r < 6; r++)
          for (int c = 0; c < 6; c++) {
            double dsdc = 0.0;
            if (r < 3 && c < 3) dsdc = 2.0 * G * ((r == c ? 1.0 : 0.0) - 1.0 / 3.0);
            else if (r >= 3 && r == c) dsdc = G;
            double dpdc = (r < 3) ? ((c < 3 ? K : 0.0) - 3.0 * K * alphaG * ddlam[c]) : 0.0;
            D6[6 * r + c] = dpdc + ratio * dsdc + s[r] * dratio[c];
          }
        if (nd == 3) {
          std::memcpy(Dp, D6, 36 * sizeof(double));
        } else {
          const int idx[3] = {0, 1, 3};
          for (int r = 0; r < 3; r++)
            for (int c = 0; c < 3; c++) Dp[3 * r + c] = D6[6 * idx[r] + idx[c]];
        }
      } else {
        std::memset(Dp, 0, (size_t)nv * nv * sizeof(double));
      }
    }
    return 0;
  }

  int commitState(int p) override
  {
    std::memcpy(&epCommit[(size_t)p * 6], &epTrial[(size_t)p * 6], 6 * sizeof(double));
    return 0;
  }
  int revertToLastCommit(int p) override
  {
    std::memcpy(&epTrial[(size_t)p * 6], &epCommit[(size_t)p * 6], 6 * sizeof(double));
    return 0;
  }
  int pendingRefusals() override { return 0; }
  double normalModulus(int) override { return M; }
  void elasticDiagonalModuli(int, double C[6]) override
  {
    if (nd == 2) { C[0] = M; C[1] = M; C[2] = G; }
    else         { C[0] = C[1] = C[2] = M; C[3] = C[4] = C[5] = G; }
  }
  bool getInitialTangent(int, double *D) const override { fillElasticTangent(D); return true; }
  bool getTangent(int p, double *D) const override
  {
    if (p == 0) linearized++;
    const int nv = (nd == 3) ? 6 : 3;
    std::memcpy(D, &tanTrial[(size_t)p * nv * nv], (size_t)nv * nv * sizeof(double));
    return true;
  }
  bool threadSafe() const override { return true; }
};

int test2DGeostaticColumn(Basis basis, bool quasiStatic)
{
  Engine eng;
  std::string err;
  const double x0[2] = {0.0, 0.0};
  const int n[2] = {2, 8};
  const double h = 0.5;
  if (!eng.setGrid(2, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = basis;
  eng.par.smallKin = 1;  // exact linear-elastic geostatic reference!
  eng.par.gravity[1] = -10.0;
  // Roller sides (xmin, xmax fix x), fixed base (ymin fix x & y)
  eng.fc.fixMask[0] = 1u;  // xmin: ux = 0
  eng.fc.fixMask[1] = 1u;  // xmax: ux = 0
  eng.fc.fixMask[2] = 3u;  // ymin: ux = uy = 0

  const double geom[4] = {0.0, 0.0, 1.0, 4.0};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  const double E = 1.0e7, nu = 0.3;
  ElasticMats mats(2, E, nu);
  MFConfig cfg;
  cfg.quasiStatic = quasiStatic;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-10;
  cfg.useOpenMP = true;
  MFStepInput in;
  MFStats st;

  if (quasiStatic) {
    std::vector<double> y0(eng.P.size());
    for (int p = 0; p < eng.P.size(); p++) y0[p] = eng.P.x[2 * p + 1];
    if (eng.advanceMatrixFree(1.0, 1.0, mats, cfg, in, st, err) != 0) {
      std::cerr << "FAIL 2D geostatic QS (" << basisName(basis) << "): " << err << "\n";
      return 1;
    }
    // Exact 1D constrained-modulus elastic column:
    //   sig_yy(y) = -rho*g*(H - y),  u_y(y) = -(rho*g/M)*(H*y - 0.5*y^2)
    double maxSigErr = 0.0, maxDispErr = 0.0;
    const double rhoG = 2000.0 * 10.0, H = 4.0;
    const double M = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double uTopRef = (rhoG / M) * (0.5 * H * H);
    for (int p = 0; p < eng.P.size(); p++) {
      const double y = y0[p];
      const double syyRef = -rhoG * (H - y);
      const double syy = eng.P.sig[3 * p + 1];
      const double uyRef = -(rhoG / M) * (H * y - 0.5 * y * y);
      const double uy = eng.P.x[2 * p + 1] - y0[p];
      maxSigErr  = std::max(maxSigErr,  std::fabs(syy - syyRef) / (rhoG * H));
      maxDispErr = std::max(maxDispErr, std::fabs(uy - uyRef) / uTopRef);
    }
    std::printf("[PASS] 2D Geostatic QS (%-8s): nAct=%3d, NR=%2d, kry=%3d, rel=%.2e, maxSigErr=%.2e, maxDispErr=%.2e\n",
                basisName(basis), st.nActiveNodes, st.newtonIters, st.krylovIters, st.relRes, maxSigErr, maxDispErr);
    const double sigTol = isBSpline(basis) ? 2.5e-2 : 4.0e-2;
    if (maxSigErr > sigTol || maxDispErr > 2.0e-2 || st.relRes > 1e-9) return 1;
  } else {
    // 5 transient Newmark steps
    for (int s = 0; s < 5; s++) {
      if (eng.advanceMatrixFree(0.01, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "FAIL 2D transient (" << basisName(basis) << "): " << err << "\n";
        return 1;
      }
    }
    std::printf("[PASS] 2D Transient 5x (%-8s): nAct=%3d, NR=%2d, kry=%3d, rel=%.2e, yTop=%.6f\n",
                basisName(basis), st.nActiveNodes, st.newtonIters, st.krylovIters, st.relRes,
                eng.P.x[2 * (eng.P.size() - 1) + 1]);
    if (st.relRes > 1e-9) return 1;
  }
  return 0;
}

int test2DNonAssocDPFooting(bool antiLock)
{
  Engine eng;
  std::string err;
  const double x0[2] = {0.0, 0.0};
  const int n[2] = {12, 8};
  const double h = 0.25;
  if (!eng.setGrid(2, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = BASIS_BSPLINE2;
  eng.par.antiLocking = antiLock ? 1 : 0;
  eng.par.gravity[1] = -9.81;
  eng.fc.fixMask[0] = 1u;
  eng.fc.fixMask[1] = 1u;
  eng.fc.fixMask[2] = 3u;

  const double geom[4] = {0.0, 0.0, 3.0, 2.0};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  NonAssocDPMats mats(2, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
  MFConfig cfg;
  cfg.quasiStatic = false;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-9;
  cfg.useOpenMP = true;

  // Footing indentation on top center [1.0, 2.0] x y=2.0
  MFStepInput in;
  const double dt = 0.02, vFoot = -0.25;  // -5 mm per step
  for (int ix = 4; ix <= 8; ix++) {
    int ijk[3] = {ix, n[1], 0};
    long ext = eng.grid.extId(ijk);
    in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
    in.prescribed.push_back(MFPrescribedDOF{ext, 1, vFoot * dt, vFoot});
  }

  MFStats st;
  int totNR = 0, totKry = 0;
  for (int s = 0; s < 5; s++) {
    if (eng.advanceMatrixFree(dt, 1.0, mats, cfg, in, st, err) != 0) {
      std::cerr << "FAIL 2D DP footing (fbar=" << antiLock << ", step=" << s << "): " << err << "\n";
      return 1;
    }
    totNR += st.newtonIters;
    totKry += st.krylovIters;
  }
  double maxEp = 0.0;
  for (double v : mats.epCommit) maxEp = std::max(maxEp, std::fabs(v));
  std::printf("[PASS] 2D Non-Assoc DP 5x (fbar=%d): nAct=%3d, totNR=%2d, totKry=%3d, rel=%.2e, maxEp=%.3e\n",
              antiLock ? 1 : 0, st.nActiveNodes, totNR, totKry, st.relRes, maxEp);
  if (!(maxEp > 1e-4) || st.relRes > 1e-8) return 1;
  return 0;
}

int test3DSoilFooting(Basis basis, int nxy, int nz, bool useOMP)
{
  Engine eng;
  std::string err;
  const double x0[3] = {0.0, 0.0, 0.0};
  const int n[3] = {nxy, nxy, nz};
  const double h = 0.5;
  if (!eng.setGrid(3, x0, h, n, err)) { std::cerr << err << "\n"; return 1; }
  eng.par.basis = basis;
  eng.par.gravity[2] = -9.81;
  eng.fc.fixMask[0] = 1u;  // xmin: ux=0
  eng.fc.fixMask[1] = 1u;  // xmax: ux=0
  eng.fc.fixMask[2] = 2u;  // ymin: uy=0
  eng.fc.fixMask[3] = 2u;  // ymax: uy=0
  eng.fc.fixMask[4] = 7u;  // zmin: ux=uy=uz=0

  const double geom[6] = {0.0, 0.0, 0.0, nxy * h, nxy * h, nz * h};
  int64_t nextId = 1;
  if (eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nextId, err) <= 0) { std::cerr << "seed failed: " << err << "\n"; return 1; }

  NonAssocDPMats mats(3, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
  MFConfig cfg;
  cfg.quasiStatic = false;
  cfg.massCutoff = 1e-6;
  cfg.tol = 1e-8;
  cfg.gmresRestart = 50;
  cfg.useOpenMP = useOMP;

  MFStepInput in;
  const double dt = 0.05, vFoot = -0.5;
  const int c0 = nxy / 3, c1 = (2 * nxy) / 3;
  for (int ix = c0; ix <= c1; ix++)
    for (int iy = c0; iy <= c1; iy++) {
      int ijk[3] = {ix, iy, nz};
      long ext = eng.grid.extId(ijk);
      in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 1, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 2, vFoot * dt, vFoot});
    }

  MFStats st;
  if (eng.advanceMatrixFree(dt, 1.0, mats, cfg, in, st, err) != 0) {
    std::cerr << "FAIL 3D DP (" << basisName(basis) << " " << nxy << "x" << nxy << "x" << nz << "): " << err << "\n";
    return 1;
  }
  double maxEp = 0.0;
  for (double v : mats.epCommit) maxEp = std::max(maxEp, std::fabs(v));
  std::printf("[PASS] 3D %-8s %2dx%2dx%2d (omp=%d): P=%6d, nAct=%5d, DOFs=%6d | NR=%2d, kry=%3d | P2G=%.3fs, solve=%.3fs, TOT=%.3fs | rel=%.2e, maxEp=%.2e\n",
              basisName(basis), nxy, nxy, nz, useOMP ? 1 : 0, eng.P.size(), st.nActiveNodes, 3 * st.nActiveNodes,
              st.newtonIters, st.krylovIters, st.wallP2GS, st.wallSolveS, st.wallTotalS, st.relRes, maxEp);
  if (st.relRes > 1e-7) return 1;
  return 0;
}

void printTaylorRow(const char *label, const MFStats &st)
{
  const double eps[5] = {1e-2, 1e-3, 1e-4, 1e-5, 1e-6};
  std::printf("\n[TAYLOR] %s (oddParticles=%d, maxRot=%.2f deg)\n",
              label, st.taylorOddCount, st.taylorMaxRotDeg);
  std::printf("  eps       | ||g(u+ev)-g(u)-e*Jv|| | relErr=err/(e*||Jv||) | log10 slope\n");
  for (int k = 0; k < 5; k++) {
    double slope = (k > 0 && st.taylorErr[k] > 0.0 && st.taylorErr[k - 1] > 0.0)
                       ? std::log10(st.taylorErr[k - 1] / st.taylorErr[k])
                       : 0.0;
    std::printf("  %.1e   | %21.3e | %21.3e | %6.3f\n",
                eps[k], st.taylorErr[k], st.taylorRel[k], slope);
  }
}

int runTaylorSuite()
{
  std::printf("\n=== R2-5 TAYLOR TEST FOR tangentMatVec (bspline2 + odd-fold boundary particles) ===\n");
  // T1: smallKin=1, Elastic, bspline2 with odd-fold fix faces
  {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {4, 6};
    eng.setGrid(2, x0, 0.5, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 1; eng.par.gravity[1] = -10.0;
    eng.fc.fixMask[0] = 1u; eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
    const double geom[4] = {0.0, 0.0, 2.0, 3.0}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nid, err);
    ElasticMats mats(2, 1.0e7, 0.3);
    MFConfig cfg; cfg.quasiStatic = true; cfg.massCutoff = 1e-6; cfg.tol = 1e-11; cfg.runTaylorTest = true;
    MFStepInput in; MFStats st;
    if (eng.advanceMatrixFree(1.0, 1.0, mats, cfg, in, st, err) != 0) return 1;
    printTaylorRow("T1: smallKin=1 Elastic bspline2 (fbar=0)", st);
  }
  // T2 & T3: Large-rotation cantilever bending (hypo smallKin=0, elastic, fbar=0 & fbar=1)
  for (int fb = 0; fb <= 1; fb++) {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {8, 8};
    eng.setGrid(2, x0, 0.5, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 0; eng.par.antiLocking = fb;
    eng.par.gravity[1] = -80.0;    // strong lateral load -> large rotation (~10-20 deg) inside grid
    eng.fc.fixMask[0] = 3u;        // clamped left face (xmin fix x & y -> odd-fold!)
    const double geom[4] = {0.0, 2.0, 3.0, 3.0}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 2000.0, nid, err);
    ElasticMats mats(2, 2.0e6, 0.3);
    MFConfig cfg; cfg.quasiStatic = false; cfg.massCutoff = 1e-6; cfg.tol = 1e-10;
    MFStepInput in; MFStats st;
    for (int s = 0; s < 4; s++) {
      cfg.runTaylorTest = (s == 3);
      if (eng.advanceMatrixFree(0.04, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "T2/T3 step " << s << " failed: " << err << "\n"; return 1;
      }
    }
    printTaylorRow(fb ? "T3: Large-Rot hypo Elastic bspline2 (fbar=1)"
                      : "T2: Large-Rot hypo Elastic bspline2 (fbar=0)", st);
  }
  // T4 & T5: Plastic Non-Associated DP footing (hypo smallKin=0, fbar=0 & fbar=1)
  for (int fb = 0; fb <= 1; fb++) {
    Engine eng; std::string err;
    const double x0[2] = {0.0, 0.0}; const int n[2] = {10, 6};
    eng.setGrid(2, x0, 0.25, n, err);
    eng.par.basis = BASIS_BSPLINE2; eng.par.smallKin = 0; eng.par.antiLocking = fb;
    eng.par.gravity[1] = -9.81;
    eng.fc.fixMask[0] = 1u; eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
    const double geom[4] = {0.0, 0.0, 2.5, 1.5}; int64_t nid = 1;
    eng.seedLattice(0, geom, 2, 1, 1, 1900.0, nid, err);
    NonAssocDPMats mats(2, eng.P.size(), 1.0e7, 0.3, 2.0e4, 30.0, 0.0);
    MFConfig cfg; cfg.quasiStatic = false; cfg.massCutoff = 1e-6; cfg.tol = 1e-10;
    MFStepInput in;
    for (int ix = 3; ix <= 7; ix++) {
      int ijk[3] = {ix, 6, 0};
      long ext = eng.grid.extId(ijk);
      in.prescribed.push_back(MFPrescribedDOF{ext, 0, 0.0, 0.0});
      in.prescribed.push_back(MFPrescribedDOF{ext, 1, -0.25 * 0.02, -0.25});
    }
    MFStats st;
    for (int s = 0; s < 3; s++) {
      cfg.runTaylorTest = (s == 2);
      if (eng.advanceMatrixFree(0.02, 1.0, mats, cfg, in, st, err) != 0) {
        std::cerr << "T4/T5 step " << s << " failed: " << err << "\n"; return 1;
      }
    }
    printTaylorRow(fb ? "T5: Plastic Non-Assoc DP hypo bspline2 (fbar=1)"
                      : "T4: Plastic Non-Assoc DP hypo bspline2 (fbar=0)", st);
  }
  return 0;
}

// WP-1483: a dense LU with partial pivoting in the place of the host's sparse solver
class DenseCoarseSolver : public MFCoarseSolver {
 public:
  bool broken = false;                 // report every matrix as singular
  int patterns = 0;                    // how many of them had a new pattern
  bool factor(int n_, const std::vector<int> &ptr, const std::vector<int> &row,
              const std::vector<double> &val, bool newPattern) override
  {
    n = n_;
    if (newPattern) patterns++;
    if (broken) return false;
    A.assign((size_t)n * n, 0.0);
    piv.assign((size_t)n, 0);
    for (int j = 0; j < n; j++)
      for (int e = ptr[j]; e < ptr[j + 1]; e++) {
        if (e > ptr[j] && row[e] <= row[e - 1]) return false;   // rows must come sorted
        A[(size_t)row[e] * n + j] = val[e];
      }
    for (int k = 0; k < n; k++) {
      int p = k;
      for (int i = k + 1; i < n; i++) if (std::fabs(A[(size_t)i * n + k]) > std::fabs(A[(size_t)p * n + k])) p = i;
      piv[k] = p;
      if (A[(size_t)p * n + k] == 0.0) return false;
      if (p != k) for (int j = 0; j < n; j++) std::swap(A[(size_t)p * n + j], A[(size_t)k * n + j]);
      for (int i = k + 1; i < n; i++) {
        const double f = (A[(size_t)i * n + k] /= A[(size_t)k * n + k]);
        if (f != 0.0) for (int j = k + 1; j < n; j++) A[(size_t)i * n + j] -= f * A[(size_t)k * n + j];
      }
    }
    return true;
  }
  bool solve(const std::vector<double> &b, std::vector<double> &x) override
  {
    x = b;
    for (int k = 0; k < n; k++) std::swap(x[k], x[piv[k]]);
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) x[i] -= A[(size_t)i * n + j] * x[j];
    for (int i = n - 1; i >= 0; i--) {
      for (int j = i + 1; j < n; j++) x[i] -= A[(size_t)i * n + j] * x[j];
      x[i] /= A[(size_t)i * n + i];
    }
    return true;
  }
 private:
  int n = 0;
  std::vector<double> A;
  std::vector<int> piv;
};

// WP-1483: a yielding footing on a slope, so that the coarse space has air parents, fixed parents and, with
// an odd cell count, a last node between two coarse ones. Four steps: the last three have increments.
// The push stays at 1.5 mm a step: from 2 mm on, Newton itself can stall at the cone's apex in this deck,
// with node blocks alone as with the coarse grid, and which run stalls is chance.
struct CoarseCase { int nd; Basis basis; int fbar; int smallKin; double ghost; bool odd; bool quasiStatic; };
int runCoarse(const CoarseCase &c, bool full, int precond, std::vector<double> &x, MFStats &sum, std::string &err)
{
  Engine eng;
  const double x0[3] = {0.0, 0.0, 0.0}, h = 0.25;
  const int nx = c.nd == 3 ? (c.odd ? 7 : 6) : (c.odd ? 11 : 10), nz = c.odd ? 5 : 6;
  const int n[3] = {nx, c.nd == 3 ? (c.odd ? 5 : 4) : nz, nz};
  eng.setGrid(c.nd, x0, h, n, err);
  eng.par.basis = c.basis; eng.par.smallKin = c.smallKin; eng.par.antiLocking = c.fbar;
  const int up = c.nd - 1;
  eng.par.gravity[up] = -9.81;
  eng.fc.fixMask[0] = eng.fc.fixMask[1] = 1u;
  if (c.nd == 3) eng.fc.fixMask[2] = eng.fc.fixMask[3] = 2u;
  eng.fc.fixMask[2 * up] = c.nd == 3 ? 7u : 3u;
  const double s = h / 2, lp[3] = {s / 2, s / 2, s / 2}, zero[3] = {0, 0, 0}, W = nx * h, H = (nz - 2) * h;
  int64_t id = 0;
  for (int i = 0; i < 2 * n[0]; i++)
    for (int j = 0; j < (c.nd == 3 ? 2 * n[1] : 1); j++)
      for (int k = 0; k < 2 * nz; k++) {
        const double X = (i + 0.5) * s, Z = (k + 0.5) * s;
        const double top = X < 0.5 * W ? H : std::max(2 * h, H - (X - 0.5 * W));
        if (Z > top) continue;
        const double q[3] = {X, c.nd == 3 ? (j + 0.5) * s : Z, Z};
        if (eng.addParticle(id++, 1, 1, 1900.0, c.nd == 3 ? s * s * s : s * s, q, lp, zero, 0, err) < 0) return 1;
      }
  NonAssocDPMats mats(c.nd, eng.P.size(), 1.0e7, 0.3, 4.0e3, 30.0, 0.0);
  MFConfig cfg;
  cfg.quasiStatic = c.quasiStatic; cfg.massCutoff = 1e-6; cfg.ghostGamma = c.ghost;
  cfg.tol = 1e-9; cfg.gmresRestart = 200; cfg.tangentFull = full;
  cfg.twoLevel = precond > 0; cfg.coarseAfter = 0; cfg.coarseIncrements = precond != 2; cfg.checkCoarse = precond > 0;
  if (precond == 4) cfg.coarseDamping = 3.0;
  DenseCoarseSolver lu;
  lu.broken = precond == 3;
  MFStepInput in;
  in.coarseSolver = &lu;
  for (int ix = 1; ix <= 3; ix++)
    for (int iy = 0; iy <= (c.nd == 3 ? 2 : 0); iy++) {
      const int ijk[3] = {ix, c.nd == 3 ? iy : nz - 2, nz - 2};
      in.prescribed.push_back(MFPrescribedDOF{eng.grid.extId(ijk), up, -0.0015, c.quasiStatic ? 0.0 : -0.075});
    }
  double worst = -1.0;
  for (int st = 0; st < 4; st++) {
    MFStats m;
    if (eng.advanceMatrixFree(0.02, 1.0, mats, cfg, in, m, err) != 0) return 1;
    worst = std::max(worst, m.coarseCheck);
    sum.newtonIters += m.newtonIters; sum.krylovIters += m.krylovIters; sum.coarseBuilds += m.coarseBuilds;
    sum.coarseFallbacks += m.coarseFallbacks; sum.coarseDofs = m.coarseDofs; sum.nActiveNodes = m.nActiveNodes;
  }
  sum.coarseCheck = worst;
  x = eng.P.x;
  double ep = 0.0;
  for (double v : mats.epCommit) ep = std::max(ep, std::fabs(v));
  sum.finalRes = ep;
  return 0;
}

// WP-1500: the folded coarse matrix against P^T K P, on a cloud of particles at random places with an unsymmetric
// tangent and F-bar. Same energy v^T K u for every pair of linear fields where no parent is missing; next to a
// fixed face, for the linear fields that are zero on it, also when the face has an odd index and no node behind
// it; below a sloping surface, in a cloud with holes and over a gap, for constant ones only (how far the linear ones are off
// is printed). And the 3^nd-point stencil, which P^T K P exceeds.
enum FoldDeck { FOLD_FULL, FOLD_FACE, FOLD_ODD_FACE, FOLD_AIR, FOLD_HOLES, FOLD_GAP };
bool foldCheck(int nd, Basis basis, FoldDeck deck)
{
  const bool odd7 = (deck == FOLD_ODD_FACE), face = (deck == FOLD_FACE || odd7), holes = (deck == FOLD_HOLES);
  const bool gap = (deck == FOLD_GAP), air = (deck == FOLD_AIR || holes || gap);
  const char *name[] = {"full", "face", "odd face", "with air", "holes", "gap"};
  Grid g;
  g.ndm = nd; g.h = 0.5; g.ghost = isBSpline(basis) ? 2 : 1;
  for (int d = 0; d < nd; d++) g.n[d] = 9;
  uint64_t seed = 12345;
  auto rnd = [&]() { seed = seed * 6364136223846793005ULL + 1442695040888963407ULL; return (double)(seed >> 40) / 16777216.0; };
  const int N = nd == 3 ? 3000 : 400;
  std::vector<std::vector<long>> sup, cor;
  std::vector<double> dW, cG, atX;
  std::vector<char> on((size_t)g.numNodes(), air || odd7 ? 0 : 1);
  for (int p = 0; p < N; p++) {
    double x[3] = {0, 0, 0};
    AxisSupport a[3], c[3];
    for (int d = 0; d < nd; d++) x[d] = g.h * (2.0 + 5.0 * rnd());
    if (gap) {                                             // a piece below the gap between two others: the middle one
      const double at[3][5] = {{4.0, 4.5, 2.5, 5.5, 6.5}, {4.0, 4.0, 2.0, 6.0, 6.0}, {4.5, 3.5, 1.5, 6.5, 5.5}};
      const double *c = at[basis == BASIS_BSPLINE3 ? 2 : basis == BASIS_BSPLINE2 ? 1 : 0];   // of its three planes
      for (int d = 0; d < nd; d++) x[d] = g.h * (c[1] + 0.4 * (rnd() - 0.5));                // has no node up there
      x[0] = g.h * (c[p % 3 == 0 ? 0 : p % 3 + 1] + 0.4 * (rnd() - 0.5));
      if (p % 3 != 0) x[1] = g.h * (c[4] + 0.4 * (rnd() - 0.5));
    }
    if (deck == FOLD_AIR && x[0] + x[nd - 1] > 4.6) { p--; continue; }
    if (odd7 && x[0] > 3.375) { p--; continue; }
    unsigned cell = 0;                                     // one cell in four holds material
    for (int d = 0; d < nd; d++) cell = 7 * cell + (unsigned)g.cellOf(d, x[d]);
    if (holes && ((cell * 2654435761u) >> 16) % 4 != 0) { p--; continue; }
    atX.push_back(x[0]);
    for (int d = 0; d < nd; d++) {
      axisSupport(g, basis, d, x[d], 0.25 * g.h, a[d]);
      axisSupport(g, BASIS_LINEAR, d, (g.cellOf(d, x[d]) + 0.5) * g.h, 0.0, c[d]);
    }
    for (int part = 0; part < 2; part++) {
      const AxisSupport *t = part == 0 ? a : c;
      std::vector<long> ids;
      for (int k = 0; k < (nd == 3 ? t[2].count : 1); k++)
        for (int j = 0; j < t[1].count; j++)
          for (int i = 0; i < t[0].count; i++) {
            const int ijk[3] = {t[0].idx[i], t[1].idx[j], nd == 3 ? t[2].idx[k] : 0};
            const double Sz = nd == 3 ? t[2].S[k] : 1.0;
            ids.push_back(g.extId(ijk));
            on[(size_t)ids.back()] = 1;
            std::vector<double> &G = part == 0 ? dW : cG;
            G.push_back(t[0].dS[i] * t[1].S[j] * Sz);
            G.push_back(t[0].S[i] * t[1].dS[j] * Sz);
            if (nd == 3) G.push_back(t[0].S[i] * t[1].S[j] * t[2].dS[k]);
          }
      (part == 0 ? sup : cor).push_back(ids);
    }
  }
  std::vector<int> loc((size_t)g.numNodes(), -1), pOff(1, 0), pLoc, odd((size_t)N, -1), cOff, cLoc;
  std::vector<long> ext;
  for (long i = 0; i < g.numNodes(); i++) if (on[(size_t)i]) { loc[(size_t)i] = (int)ext.size(); ext.push_back(i); }
  std::vector<double> Fi((size_t)N * nd * nd, 0.0), vol((size_t)N, 1.0);
  for (int p = 0; p < N; p++) {
    for (long id : sup[p]) pLoc.push_back(loc[(size_t)id]);
    pOff.push_back((int)pLoc.size());
    cOff.push_back((int)cLoc.size());
    for (long id : cor[p]) cLoc.push_back(loc[(size_t)id]);
    for (int d = 0; d < nd; d++) Fi[(size_t)(p * nd + d) * nd + d] = 1.0;
  }
  const std::vector<unsigned char> avg((size_t)N, 1);
  std::vector<char> isFixed(ext.size() * nd, 0);
  for (size_t i = 0; face && i < ext.size(); i++) {        // the particles start at the face x = 2h or end at x = 7h
    int ijk[3];
    g.extIJK(ext[i], ijk);
    for (int c = 0; (odd7 ? ijk[0] >= 7 : ijk[0] <= 2) && c < nd; c++) isFixed[i * nd + c] = 1;
  }
  MFElementView v;
  v.nd = nd; v.nAct = (int)ext.size(); v.pOff = pOff.data(); v.pLoc = pLoc.data(); v.pOddOff = odd.data();
  v.pdW = dW.data(); v.cornerOff = cOff.data(); v.corner = cLoc.data(); v.avg = avg.data(); v.cornerG = cG.data();
  v.Fi = Fi.data(); v.vol = vol.data(); v.isFixed = isFixed.data();
  double D[2][9][9], T[2][9];
  for (int q = 0; q < 2; q++)
    for (int i = 0; i < 9; i++) { T[q][i] = rnd() - 0.5; for (int j = 0; j < 9; j++) D[q][i][j] = rnd() - 0.5 + (i == j ? 2.0 : 0.0); }
  auto kernel = [&](int, bool, const double *L, const double *Lh, double *S, double &beta, double &pbar) {
    for (int i = 0; i < 9; i++) {
      for (int j = 0; j < 9; j++) S[i] += D[0][i][j] * L[j] + D[1][i][j] * Lh[j];
      beta += T[0][i] * L[i] + T[1][i] * Lh[i];
    }
    pbar = 0.3;
  };
  auto loop = [](long n, auto &&fn) { fn(0L, n, 0); };
  auto backwards = [](long n, auto &&fn) { for (long i = n; i-- > 0; ) fn(i, i + 1, 0); };
  const std::vector<double> nodal(ext.size(), 0.0);
  MFCoarse A[2];
  std::vector<double> blk, blk2, E[2];
  bool apart = true;
  const int nf = face ? nd : nd * (nd + 1);                // the fields: constants, then linear ones
  long nnz[2], full = 1;
  for (int q = 0; q < 2; q++) {
    A[q].setup(g, ext, v, N, q == 1, loop);
    A[q].setFixedMask(isFixed.data());
    A[q].assemble(v, nodal, blk, kernel, loop);
    // the bins of one colour run at the same time, so they must share no entry, of the matrix or of the node
    // blocks: then their order does not matter to the last bit
    MFCoarse B = A[q];
    B.assemble(v, nodal, blk2, kernel, backwards);
    const int n = A[q].nCoarse();
    apart = apart && blk == blk2;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) apart = apart && A[q].entry(i, j) == B.entry(i, j);
    nnz[q] = A[q].nonzeros();
    std::vector<double> U((size_t)n * nf, 0.0), x;
    for (int j = 0; j < n; j++) {
      A[q].column(j, x);
      for (size_t i = 0; i < x.size(); i++) {
        int ijk[3];
        g.extIJK(ext[i / nd], ijk);
        if (x[i] == 0.0 || ijk[0] % 2 != 0 || ijk[1] % 2 != 0 || ijk[2] % 2 != 0) continue;
        const int c = (int)(i % nd);
        U[(size_t)j * nf + c] = face ? ijk[0] - (odd7 ? 7.0 : 2.0) : 1.0;
        for (int d = 0; !face && d < nd; d++) U[(size_t)j * nf + nd * (d + 1) + c] = ijk[d];
      }
    }
    E[q].assign((size_t)nf * nf, 0.0);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        const double e = A[q].entry(i, j);
        for (int a = 0; e != 0.0 && a < nf; a++)
          for (int b = 0; b < nf; b++) E[q][(size_t)a * nf + b] += U[(size_t)i * nf + a] * e * U[(size_t)j * nf + b];
      }
  }
  // a region away from the face whose stiffness is round-off beside the rest: the known solution passes, so only the
  // test of the diagonal can refuse the folded matrix, before the solver sees it; unfolded, small rows are sound
  bool refused = true;
  if (odd7) {
    struct Counting : DenseCoarseSolver {
      int calls = 0;
      bool factor(int n, const std::vector<int> &ptr, const std::vector<int> &row, const std::vector<double> &a, bool np) override
      { calls++; return DenseCoarseSolver::factor(n, ptr, row, a, np); }
    };
    for (int soft = 0; soft < 2; soft++) {
      for (int p = 0; soft && p < N; p++) if (atX[p] < 5.1 * g.h) vol[p] = 1e-17;
      for (int q = 0; q < 2; q++) {
        Counting lu;
        A[q].assemble(v, nodal, blk, kernel, loop);
        const bool taken = A[q].factor(lu);
        refused = refused && taken == !(soft && q == 1) && lu.calls == (taken ? 1 : 0);
      }
    }
  }
  double diff = 0.0, off = 0.0, big = 0.0, top = (double)N;   // the scale of an energy: N particles, unit moduli
  for (int a = 0; a < nf; a++)
    for (int b = 0; b < nf; b++) {
      const double e0 = E[0][(size_t)a * nf + b], e = std::fabs(e0 - E[1][(size_t)a * nf + b]);
      big = std::max(big, std::fabs(e0));
      off = std::max(off, e);
      if (!air || a < nd || b < nd) diff = std::max(diff, e);
    }
  for (int d = 0; d < nd; d++) full *= 3;
  full *= (long)nd * A[1].nCoarse();
  // on a full lattice the outermost functions lose their particles to folding and are taken out
  const bool ok = apart && refused && (air ? A[1].nCoarse() == A[0].nCoarse() : A[1].nCoarse() <= A[0].nCoarse()) && diff < 1e-10 * top && nnz[1] <= full && nnz[0] > nnz[1] &&
                  big > 1e-3 * top;
  std::printf("[%s] fold %dD %-8s %s: functions %d -> %d, entries %ld -> %ld, energies differ by %.1e of %.1e", ok ? "PASS" : "FAIL",
              nd, basisName(basis), name[deck], A[0].nCoarse(), A[1].nCoarse(), nnz[0], nnz[1], diff, big);
  if (!apart) std::printf(", BINS OF ONE COLOUR OVERLAP");
  if (!refused) std::printf(", A ROUND-OFF DIAGONAL IS NOT REFUSED, OR A SOUND ONE IS");
  if (air) std::printf(", linear fields by %.1e", off);
  std::printf("\n");
  return ok;
}

// WP-1500: a loose piece of material over a gap, held to the body by one row of nodes only. Folding can take that
// tie away. With coarse grid and with node blocks the step must end in the same place, and no solve may fall back.
// patterns = how often the step set up: 2 where folding is refused and the unfolded matrix takes over.
// dt = 0 is a quasi-static step. With inertia the matrix is not singular, and only its amplifying cycles tell.
struct LooseCase { const char *name; Basis basis; int nx, ny; double top, cx, cy, sp; int cn, cm, patterns; double dt; };
int runLoose(const LooseCase &c, bool twoLevel, std::vector<double> &x, MFStats &m, int &patterns, std::string &err)
{
  Engine eng;
  const double x0[2] = {0.0, 0.0}, lp[3] = {0.25, 0.25, 0.25}, zero[3] = {0, 0, 0};
  const int n[2] = {c.nx, c.ny};
  eng.setGrid(2, x0, 1.0, n, err);
  eng.par.basis = c.basis; eng.par.smallKin = 0; eng.par.antiLocking = 0; eng.par.gravity[1] = -9.81;
  eng.fc.fixMask[0] = eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
  int64_t id = 0;
  auto add = [&](double X, double Y) {
    const double q[2] = {X, Y};
    return eng.addParticle(id++, 1, 1, 1900.0, 0.25, q, lp, zero, 0, err) >= 0;
  };
  for (double y = c.top; y > 0.0; y -= 0.5)
    for (int i = 0; i < 2 * c.nx; i++) if (!add(0.5 * (i + 0.5), y)) return 1;
  for (int i = 0; i < c.cn; i++)
    for (int j = 0; j < c.cm; j++) if (!add(c.cx + i * c.sp, c.cy + j * c.sp)) return 1;
  ElasticMats mats(2, 1.0e7, 0.3);
  MFConfig cfg;
  cfg.quasiStatic = c.dt == 0.0; cfg.massCutoff = 0.05; cfg.tol = 1e-6; cfg.twoLevel = twoLevel; cfg.coarseAfter = 0;
  DenseCoarseSolver lu;
  MFStepInput in;
  in.coarseSolver = &lu;
  if (eng.advanceMatrixFree(c.dt == 0.0 ? 0.02 : c.dt, 1.0, mats, cfg, in, m, err) != 0) return 1;
  patterns = lu.patterns;
  x = eng.P.x;
  return 0;
}
bool looseCheck(const LooseCase &c)
{
  std::vector<double> x[2];
  MFStats m[2];
  std::string err[2];
  int patterns = 0;
  bool ok = true;
  for (int k = 0; k < 2; k++) ok = runLoose(c, k == 1, x[k], m[k], patterns, err[k]) == 0 && ok;
  double d = 0.0;
  for (size_t i = 0; ok && i < x[0].size(); i++) d = std::max(d, std::fabs(x[1][i] - x[0][i]));
  ok = ok && d < 1e-5 && m[1].coarseBuilds > 0 && m[1].coarseFallbacks == 0 && m[1].krylovIters < m[0].krylovIters &&
       patterns == c.patterns;
  std::printf("[%s] loose %-8s %-8s: Newton %d, %d | Krylov %d -> %d, builds %d, set up %d, fallbacks %d | dx %.1e %s\n",
              ok ? "PASS" : "FAIL", c.name, basisName(c.basis), m[0].newtonIters, m[1].newtonIters, m[0].krylovIters,
              m[1].krylovIters, m[1].coarseBuilds, patterns, m[1].coarseFallbacks, d, err[1].c_str());
  return ok;
}

// WP-1500: when a build is renewed, on a yielding slope of 4,080 particles (`fine` 2). `friction`:
// c 10 and 30 degrees without dilation instead of J2, and the last step shakes the slope.
MFConfig slopeConfig(bool full = true)
{
  MFConfig cfg;
  cfg.quasiStatic = true; cfg.tol = 1e-5; cfg.twoLevel = true; cfg.tangentFull = full;
  return cfg;
}
int runSlope(int steps, double load, int coarseAfter, int maxNewton, MFCoarseSolver &lu, MFStats &m, std::string &err,
             bool friction = false, int fine = 2, MFConfig cfg = slopeConfig(), const int **iterate = nullptr)
{
  Engine eng;
  const double x0[2] = {0.0, 0.0}, h = 1.25 / fine, s = h / 2, lp[3] = {s / 2, s / 2, s / 2}, zero[3] = {0, 0, 0};
  const int n[2] = {32 * fine, 14 * fine};
  eng.setGrid(2, x0, h, n, err);
  eng.par.basis = BASIS_GIMP; eng.par.antiLocking = 1; eng.par.gravity[1] = -30.0;
  eng.fc.fixMask[0] = eng.fc.fixMask[1] = 1u; eng.fc.fixMask[2] = 3u;
  int64_t id = 0;
  for (int i = 0; i < 2 * n[0]; i++) {
    const double X = (i + 0.5) * s, top = X <= 15.0 ? 15.0 : X >= 25.0 ? 5.0 : 30.0 - X;
    for (int k = 0; (k + 0.5) * s < top; k++) {
      const double q[3] = {X, (k + 0.5) * s, 0.0};
      if (eng.addParticle(id++, 1, 1, 2.0, s * s, q, lp, zero, 0, err) < 0) return 1;
    }
  }
  NonAssocDPMats mats(2, eng.P.size(), 5.0e4, 0.3, friction ? 10.0 : 50.0, friction ? 30.0 : 0.0, 0.0);
  if (!friction) mats.kF = 50.0;                           // friction angle zero: J2
  if (iterate) *iterate = &mats.linearized;
  cfg.maxNewton = maxNewton; cfg.coarseAfter = coarseAfter;
  MFStepInput in;
  in.coarseSolver = &lu;
  for (int st = 0; st < steps; st++) {
    m = MFStats();
    const bool shake = friction && st == steps - 1;
    if (shake) { cfg.quasiStatic = false; eng.par.gravity[0] = 9.0 * std::sin(0.4 * 3.14159265358979323846); }
    if (eng.advanceMatrixFree(shake ? 0.1 : 1.0, shake ? load : load * (st + 1), mats, cfg, in, m, err) != 0) return 1;
  }
  return 0;
}
// The second Newton iterate meets an aged build whose cycles amplify `bad` times and then do nothing. With 1 it is
// renewed after 16 iterations too many, and the new build amplifies nine times, which must not count as ten; with
// more it is let go after the second. `aged` counts its cycles.
class ScriptedSolver : public DenseCoarseSolver {
 public:
  int good = 1 << 30, bad = 1, builds = 0, solves = 0, aged = 0;
  bool factor(int n, const std::vector<int> &ptr, const std::vector<int> &row, const std::vector<double> &val, bool np) override
  {
    builds++;
    solves = -1;                                           // the known solution of factor()
    return DenseCoarseSolver::factor(n, ptr, row, val, np);
  }
  bool solve(const std::vector<double> &b, std::vector<double> &x) override
  {
    DenseCoarseSolver::solve(b, x);
    const int at = solves++ - (builds == 1 ? good : 0);
    if (builds == 1 && at >= 0) aged++;
    const double f = at < 0 ? 1.0 : builds == 1 ? (at < bad ? -50.0 : 0.0) : (builds == 2 && bad == 1 && at < 9) ? -50.0 : 1.0;
    for (double &a : x) a *= f;
    return true;
  }
};
// WP-1500: which Newton iterates begin on an aged build. The material counts the iterates, so the solver knows how old
// the build is that it serves, and the script makes its cycles useless (no correction) or amplifying by that age. Few
// iterations a solve on a slope that hardly yields: many iterates, far from collapse, so the schedule is the rule's alone.
enum ScheduleDeck { AGED_AMPLIFIES, AGED_IDLES, AGED_BETTER_THEN_IDLES, BUILT_IN_A_SOLVE, FIRST_AMPLIFIES };
class ScheduleSolver : public DenseCoarseSolver {
 public:
  explicit ScheduleSolver(ScheduleDeck d) : deck(d) {}
  const int *iterate = nullptr;
  std::vector<int> age;                                    // by iterate, of the build it begins on; -1 = none
  bool factor(int n, const std::vector<int> &ptr, const std::vector<int> &row, const std::vector<double> &val, bool np) override
  {
    if (before < 0) before = *iterate - 1;                 // the first build is made in the first iterate
    made = *iterate - before;
    builds++;
    known = true;                                          // the known solution of factor(); no increments in a first step
    return DenseCoarseSolver::factor(n, ptr, row, val, np);
  }
  bool solve(const std::vector<double> &b, std::vector<double> &x) override
  {
    DenseCoarseSolver::solve(b, x);
    if (known) { known = false; return true; }
    const int it = *iterate - before, old = it - made;
    if ((int)age.size() <= it) { age.resize((size_t)it + 1, -1); cycles = 0; }
    if (age[it] < 0) age[it] = old;
    cycles++;
    double f = 1.0;
    if (deck == AGED_AMPLIFIES && old > 0) f = -50.0;
    if (deck == FIRST_AMPLIFIES && builds == 1) f = -50.0;
    if (deck == AGED_IDLES && old > 0) f = 0.0;
    if (deck == AGED_BETTER_THEN_IDLES && (old > 4 || (old == 0 && cycles <= 7))) f = 0.0;
    for (double &a : x) a *= f;
    return true;
  }
 private:
  ScheduleDeck deck;
  int before = -1, made = 0, cycles = 0, builds = 0;
  bool known = false;
};
bool scheduleCheck(ScheduleDeck deck, bool full)
{
  const int perSolve[] = {2, 6, 8, 8, 14};
  const char *name[] = {"lost builds", "worth of a build", "no credit", "no measure", "new one lost"};
  MFConfig cfg = slopeConfig(full);
  cfg.tol = 1e-10; cfg.gmresRestart = perSolve[deck]; cfg.maxRestarts = 1; cfg.tangentPinned = true;
  ScheduleSolver lu(deck);
  MFStats m;
  std::string err;
  bool ok = runSlope(1, 0.3, deck == BUILT_IN_A_SOLVE ? 3 : 0, 32, lu, m, err, false, 1, cfg, &lu.iterate) == 0 &&
            m.coarseFallbacks == 0 && m.fdFallbackSteps == 0;
  const std::vector<int> &age = lu.age;                    // iterates count from 1
  const int n = (int)age.size() - 1;
  int oldest = 0, first = 0;                               // the first build serves `first` iterates
  for (int i = 1; i <= n; i++) oldest = std::max(oldest, age[i]);
  while (first < n && age[first + 1] == first) first++;
  if (deck == AGED_AMPLIFIES) {                            // each lost build makes the next 4, 8, 16 iterates build their own
    ok = ok && n >= 17;
    for (int i = 1; i <= n; i++) ok = ok && (age[i] > 0) == (i == 2 || i == 7 || i == 16);
  } else if (deck == AGED_IDLES) {                         // some 4 iterations too many a solve: 8 are reached in 2 or 3
    ok = ok && n >= 9 && oldest <= 5 && first >= 2 && first + 2 <= n && age[first + 1] == 0 &&
         age[first + 2] == 1;                              // the build after it starts from none again
  } else if (deck == AGED_BETTER_THEN_IDLES) {             // the good solves of ages 1 to 4 must not pay for the later ones
    ok = ok && first >= 6 && first <= 12 && n > first;
  } else {                                                 // the build made after 3 iterations of a solve, or after a new one
    ok = ok && n >= 3 && age[1] == 0 && age[2] == 0 && age[3] == 1;   // was lost in it, serves that solve only
  }
  std::printf("[%s] reuse schedule, %-16s tangent=%-7s: fallbacks %d, first build serves %d, age by iterate", ok ? "PASS" : "FAIL",
              name[deck], full ? "full" : "reduced", m.coarseFallbacks, first);
  for (int i = 1; i <= n; i++) std::printf(" %d", age[i]);
  std::printf(" %s\n", err.c_str());
  return ok;
}
bool reuseCheck()
{
  std::string err;
  MFStats m;
  DenseCoarseSolver lu;
  // near collapse, where aged builds often fail: the whole rule on real matrices, a build counted as 8 iterations. The
  // bound leaves room for another compiler's Newton path, so it does not see single parts; the schedules below do
  bool ok = runSlope(2, 0.243, 80, 60, lu, m, err) == 0 && m.krylovIters + 8 * m.coarseBuilds < 2000 && m.coarseFallbacks == 0;
  std::printf("[%s] reuse near collapse: Newton %d, Krylov %d, builds %d, fallbacks %d %s\n", ok ? "PASS" : "FAIL",
              m.newtonIters, m.krylovIters, m.coarseBuilds, m.coarseFallbacks, err.c_str());
  // a slope with friction is shaken: the first iterate is elastic and builds after 80 iterations, the next ones slide.
  // That first build must not serve them. A build costs about 8 iterations; one for every iterate makes 353 in all
  MFStats f;
  const bool sliding = runSlope(2, 0.6, 80, 40, lu, f, err, true, 3) == 0 && f.krylovIters + 8 * f.coarseBuilds < 440 &&
                       f.coarseFallbacks == 0;
  std::printf("[%s] reuse with friction, shaken: Newton %d, Krylov %d, builds %d, fallbacks %d %s\n", sliding ? "PASS" : "FAIL",
              f.newtonIters, f.krylovIters, f.coarseBuilds, f.coarseFallbacks, err.c_str());
  bool rule = true;
  for (int full = 1; full >= 0; full--) {                  // `mpm tangent`
    const MFConfig cfg = slopeConfig(full != 0);
    ScriptedSolver one, two, three;
    runSlope(1, 0.3, 0, 1, one, m, err, false, 2, cfg);    // one iterate only, to count its cycles
    two.good = three.good = m.krylovIters;
    three.bad = 100;
    err.clear();
    // the build that was lost makes the next four iterates build their own, and those are all there are
    MFStats r, q;
    const bool renewed = runSlope(1, 0.3, 0, 25, two, r, err, false, 2, cfg) == 0 && two.builds == r.newtonIters &&
                         two.aged > 16 && two.aged < 25 && r.coarseFallbacks == 0 &&
                         runSlope(1, 0.3, 0, 25, three, q, err, false, 2, cfg) == 0 && three.builds == q.newtonIters &&
                         three.aged == 2 && q.coarseFallbacks == 0;
    std::printf("[%s] reuse renewed in a solve, tangent=%s: first iterate %d cycles; aged %d and %d; Newton %d and %d, builds %d and %d,"
                " fallbacks %d and %d %s\n", renewed ? "PASS" : "FAIL", full ? "full" : "reduced", two.good, two.aged, three.aged,
                r.newtonIters, q.newtonIters, two.builds, three.builds, r.coarseFallbacks, q.coarseFallbacks, err.c_str());
    rule = rule && renewed;
    for (ScheduleDeck d : {AGED_AMPLIFIES, AGED_IDLES, AGED_BETTER_THEN_IDLES, BUILT_IN_A_SOLVE, FIRST_AMPLIFIES}) rule = scheduleCheck(d, full != 0) && rule;
  }
  return ok && sliding && rule;
}

int runCoarseSuite()
{
  int rc = 0, exact = 0, reduced = 0;
  for (int nd = 2; nd <= 3; nd++)
    for (Basis b : {BASIS_GIMP, BASIS_BSPLINE2, BASIS_BSPLINE3})
      for (FoldDeck deck : {FOLD_FULL, FOLD_FACE, FOLD_ODD_FACE, FOLD_AIR, FOLD_HOLES, FOLD_GAP}) if (!foldCheck(nd, b, deck)) rc = 1;
  const LooseCase loose[] = {{"clump", BASIS_GIMP, 12, 9, 3.97, 6.05, 6.03, 0.45, 2, 2, 1, 0.0},
                             {"clump", BASIS_BSPLINE3, 12, 9, 3.97, 6.05, 6.03, 0.45, 2, 2, 1, 0.0},
                             {"block", BASIS_GIMP, 12, 12, 3.97, 4.05, 6.03, 0.5, 8, 4, 2, 0.0},
                             {"block", BASIS_BSPLINE2, 12, 12, 3.73, 4.96, 6.11, 0.5, 6, 4, 2, 0.0},
                             {"shaken", BASIS_BSPLINE2, 12, 12, 3.73, 4.96, 6.11, 0.5, 6, 4, 2, 1.0}};
  for (const LooseCase &c : loose) if (!looseCheck(c)) rc = 1;
  if (!reuseCheck()) rc = 1;
  const CoarseCase cases[] = {
      {2, BASIS_GIMP, 1, 0, -2.0, false, true},     {2, BASIS_GIMP, 1, 0, -2.0, true, true},
      {2, BASIS_LINEAR, 0, 0, -2.0, true, true},    {2, BASIS_BSPLINE2, 1, 0, -2.0, true, false},
      {2, BASIS_BSPLINE3, 1, 0, -2.0, false, true}, {2, BASIS_GIMP, 1, 1, 0.01, true, false},
      {3, BASIS_GIMP, 1, 0, -2.0, true, true},      {3, BASIS_GIMP, 0, 0, -1.0, false, true},
      {3, BASIS_BSPLINE2, 1, 0, -2.0, false, true}};
  for (int full = 1; full >= 0; full--)          // `mpm tangent` (WP-318); small kinematics has one tangent only
  for (const CoarseCase &c : cases) {
    if (!full && c.smallKin) continue;
    std::vector<double> x[5];
    MFStats m[5];
    std::string err;
    bool ok = true;
    for (int k = 0; k < 5; k++)        // node blocks; two-level; without increments; a singular matrix; sweeps that amplify
      if (runCoarse(c, full != 0, k, x[k], m[k], err) != 0) { std::printf("[FAIL] run %d: %s\n", k, err.c_str()); ok = false; }
    double d[5] = {0, 0, 0, 0, 0};
    for (int k = 1; ok && k < 5; k++)
      for (size_t i = 0; i < x[0].size(); i++) d[k] = std::max(d[k], std::fabs(x[k][i] - x[0][i]));
    ok = ok && m[1].coarseCheck >= 0.0 && m[1].coarseCheck < 1e-12 && m[2].coarseCheck < 1e-12 &&
         std::max(std::max(d[1], d[2]), std::max(d[3], d[4])) < 1e-8 && m[1].finalRes > 1e-5 && m[1].krylovIters < m[0].krylovIters &&
         m[1].coarseFallbacks == 0 && m[3].coarseBuilds == 0 && m[3].coarseFallbacks == m[3].newtonIters &&
         m[4].coarseFallbacks > 0 && m[4].krylovIters < m[0].krylovIters + 40 * m[4].newtonIters;
    if (!c.smallKin) (full ? exact : reduced) += m[0].krylovIters + m[1].krylovIters + m[2].krylovIters;
    std::printf("[%s] coarse %dD %-8s tangent=%s fbar=%d smallKin=%d ghost=%g odd=%d qs=%d: nodes %d, coarse %d, plastic %.1e | check %.1e %.1e"
                " | Krylov %d -> %d, %d, %d | Newton %d, %d, %d, %d, %d | amplifying: %d solves dropped | dx %.1e %.1e %.1e %.1e\n",
                ok ? "PASS" : "FAIL", c.nd, basisName(c.basis), full ? "full" : "reduced", c.fbar, c.smallKin, c.ghost, c.odd,
                c.quasiStatic, m[1].nActiveNodes, m[1].coarseDofs, m[1].finalRes, m[1].coarseCheck, m[2].coarseCheck, m[0].krylovIters,
                m[1].krylovIters, m[2].krylovIters, m[4].krylovIters, m[0].newtonIters, m[1].newtonIters,
                m[2].newtonIters, m[3].newtonIters, m[4].newtonIters, m[4].coarseFallbacks, d[1], d[2], d[3], d[4]);
    if (!ok) rc = 1;
  }
  if (exact == reduced) { std::printf("[FAIL] the two tangents solve the same systems\n"); rc = 1; }
  return rc;
}

}  // namespace

int main(int argc, char **argv)
{
  bool bench3d = false, doTaylor = false;
  for (int i = 1; i < argc; i++) {
    if (std::strcmp(argv[i], "--bench3d") == 0) bench3d = true;
    if (std::strcmp(argv[i], "--taylor") == 0)  doTaylor = true;
    if (std::strcmp(argv[i], "--coarse") == 0)  return runCoarseSuite();
  }
  if (doTaylor) return runTaylorSuite();

  int rc = 0;
  rc |= test2DGeostaticColumn(BASIS_LINEAR,   true);
  rc |= test2DGeostaticColumn(BASIS_GIMP,     true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE2, true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE3, true);
  rc |= test2DGeostaticColumn(BASIS_BSPLINE2, false);
  rc |= test2DNonAssocDPFooting(false);
  rc |= test2DNonAssocDPFooting(true);
  rc |= test3DSoilFooting(BASIS_BSPLINE2, 6, 4, true);
  rc |= test3DSoilFooting(BASIS_BSPLINE3, 6, 4, true);

  if (bench3d && rc == 0) {
    std::printf("\n=== 3D LARGE-SCALE MATRIX-FREE IMPLICIT MPM BENCHMARK (Non-Associated DP, phi=30, psi=0) ===\n");
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 10, 6, false);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 10, 6, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 14, 8, false);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 14, 8, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 20, 10, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE2, 26, 12, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE3, 14, 8, true);
    rc |= test3DSoilFooting(BASIS_BSPLINE3, 20, 10, true);
  }
  return rc;
}
