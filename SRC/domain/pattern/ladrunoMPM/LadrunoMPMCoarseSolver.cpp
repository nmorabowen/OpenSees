/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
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

// Ladruno WP-1483: the direct solver behind `mpm solver matrixFree -precond twoLevel`: Eigen's supernodal
// sparse LU with partial pivoting. The coarse matrix has a few thousand rows and may be unsymmetric. One
// thread, so it cannot make a run depend on the thread count.

#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "LadrunoMPMPattern.h"

namespace {
class EigenCoarseSolver : public ladruno_mpm::MFCoarseSolver {
 public:
  bool factor(int n, const std::vector<int> &ptr, const std::vector<int> &row,
              const std::vector<double> &val, bool newPattern) override
  {
    const Eigen::Map<const Matrix> A(n, n, (int)row.size(), ptr.data(), row.data(), val.data());
    if (newPattern) lu.analyzePattern(A);
    lu.factorize(A);
    return lu.info() == Eigen::Success;
  }
  bool solve(const std::vector<double> &b, std::vector<double> &x) override
  {
    const Eigen::Map<const Eigen::VectorXd> rhs(b.data(), (int)b.size());
    x.resize(b.size());
    Eigen::Map<Eigen::VectorXd>(x.data(), (int)x.size()) = lu.solve(rhs);
    return lu.info() == Eigen::Success;
  }
 private:
  typedef Eigen::SparseMatrix<double> Matrix;
  Eigen::SparseLU<Matrix, Eigen::NaturalOrdering<int>> lu;       // the caller orders by nested dissection
};
}  // namespace

std::unique_ptr<ladruno_mpm::MFCoarseSolver>
ladruno_newMPMCoarseSolver()
{
  return std::unique_ptr<ladruno_mpm::MFCoarseSolver>(new EigenCoarseSolver);
}
