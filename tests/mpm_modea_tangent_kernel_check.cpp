// WP-318, gate T11: ladruno_hypo::hypoSpatialModulus against the numpy oracle, without building OpenSees.
//
// Normative text: Ladruno_implementation/318_mpm_modea_tangent.md, sections 2.2 and 7. The cases file is
// written by `python tests/mpm_modea_tangent_reference.py --write`: one `case <d>` line, then Fn, F1,
// Dmat, sigma and S row by row. Usage: mpm_modea_tangent_kernel_check <cases file>
// Prints one line per case with the relative error (Frobenius), and exits 1 when one exceeds 1e-12.

#include "LadrunoHypoKernel.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool readBlock(std::ifstream &in, int n, std::vector<double> &out)
{
  out.assign((size_t)n, 0.0);
  for (int i = 0; i < n; i++)
    if (!(in >> out[(size_t)i])) return false;
  return true;
}

} // namespace

int main(int argc, char **argv)
{
  if (argc < 2) { std::fprintf(stderr, "usage: %s <cases file>\n", argv[0]); return 2; }
  std::ifstream in(argv[1]);
  if (!in) { std::fprintf(stderr, "cannot open %s\n", argv[1]); return 2; }
  int count = 0, bad = 0;
  std::string word;
  while (in >> word) {
    if (word[0] == '#') { std::string rest; std::getline(in, rest); continue; }
    int d = 0;
    if (word != "case" || !(in >> d) || (d != 2 && d != 3)) { std::fprintf(stderr, "bad case line\n"); return 2; }
    const int nv = (d == 2) ? 3 : 6, nn = d * d;
    std::vector<double> Fn, F1, D, sig, ref;
    if (!readBlock(in, nn, Fn) || !readBlock(in, nn, F1) || !readBlock(in, nv * nv, D) ||
        !readBlock(in, nn, sig) || !readBlock(in, nn * nn, ref)) {
      std::fprintf(stderr, "case %d is cut short\n", count + 1);
      return 2;
    }
    std::vector<double> S((size_t)(nn * nn), 0.0);
    const int rc = ladruno_hypo::hypoSpatialModulus(d, Fn.data(), F1.data(), D.data(), sig.data(), S.data());
    double e2 = 0.0, r2 = 0.0;
    for (int k = 0; k < nn * nn; k++) {
      e2 += (S[(size_t)k] - ref[(size_t)k]) * (S[(size_t)k] - ref[(size_t)k]);
      r2 += ref[(size_t)k] * ref[(size_t)k];
    }
    const double rel = std::sqrt(e2 / r2);
    const bool ok = rc == 0 && rel <= 1.0e-12;
    // an inverted trial state is refused, not inverted silently
    std::vector<double> X(F1);
    for (int j = 0; j < d; j++) X[(size_t)j] = -X[(size_t)j];
    const bool refused = ladruno_hypo::hypoSpatialModulus(d, Fn.data(), X.data(), D.data(), sig.data(), S.data()) == -1;
    count++;
    bad += !(ok && refused);
    std::printf("[%s] case %d d=%d rc=%d rel=%.3e inverted %s\n", ok && refused ? "PASS" : "FAIL", count, d, rc, rel,
                refused ? "refused" : "ACCEPTED");
  }
  std::printf("cases %d failed %d\n", count, bad);
  return (count > 0 && bad == 0) ? 0 : 1;
}
