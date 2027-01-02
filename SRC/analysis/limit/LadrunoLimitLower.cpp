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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 01/2027
//
// LadrunoLimitLower -- see the header. Numbers in parentheses are sections of Ladruno_implementation/237f_solve_steps.md.

#include "LadrunoLimitLower.h"

#include <algorithm>
#include <cmath>

namespace ladruno_limit {

namespace {

double norm(const double *v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

double largest(const std::vector<double> &values)
{
  double out = 0.0;
  for (double v : values) out = std::max(out, std::fabs(v));
  return out;
}

// The power of two below v: a unit needs only the order of magnitude, and this one costs no digit.
double powerOfTwo(double v) { return v > 0.0 && std::isfinite(v) ? std::ldexp(1.0, std::ilogb(v)) : 1.0; }

}  // namespace

LowerSolve::LowerSolve(const Problem &p, const Query &q)
    : problem(p), query(q), ray(!q.isSupport()), loads(footingLoads(p, q)), footingArea(p.footings.size(), 0.0)
{
  double low[3], high[3];
  for (int c = 0; c < 3; c++) low[c] = high[c] = p.nodes[c];
  for (i64 a = 0; a < p.numNodes(); a++)
    for (int c = 0; c < 3; c++) {
      low[c] = std::min(low[c], p.node(a)[c]);
      high[c] = std::max(high[c], p.node(a)[c]);
    }
  const double diagonal[3] = {high[0] - low[0], high[1] - low[1], high[2] - low[2]};
  L_ref = norm(diagonal);
  for (i64 row = 0; row < p.numFacets(); row++) {
    const BoundarySet &item = p.sets[p.facetSet[row]];
    if (item.kind == SetKind::Footing) footingArea[item.footing] += p.element(p.facets[2 * row]).area[p.facets[2 * row + 1]];
  }

  // s_unit and f_unit (4.3): the size of the strength and the fixed loads, and that of the reference loads
  std::vector<bool> used(p.regions.size(), false);   // a region without elements does not count
  for (i64 e = 0; e < p.numTets(); e++) used[p.elementRegion[e]] = true;
  double reference = largest(p.t1);
  stressSize = largest(p.t0);
  interiorNeeded = stressSize > 0.0;
  for (std::size_t r = 0; r < p.regions.size(); r++) {
    const Region &region = p.regions[r];
    interiorNeeded = interiorNeeded || norm(region.b0) > 0.0 || !(region.k > 0.0);
    if (!used[r]) continue;
    stressSize = std::max({stressSize, region.k, L_ref * norm(region.b0)});
    reference = std::max(reference, L_ref * norm(region.b1));
  }
  double work = 0.0;   // o_unit
  for (std::size_t f = 0; f < p.footings.size(); f++) {
    const double area = footingArea[f];
    const double *F0 = loads.F0[f].data(), *F1 = loads.F1[f].data();
    work += area * (norm(F1) + L_ref * norm(F1 + 3));
    if (!ray) continue;
    interiorNeeded = interiorNeeded || norm(F0) > 0.0 || norm(F0 + 3) > 0.0;
    stressSize = std::max({stressSize, norm(F0) / area, norm(F0 + 3) / (area * L_ref)});
    reference = std::max({reference, norm(F1) / area, norm(F1 + 3) / (area * L_ref)});
  }
  if (!hasStress()) return;
  sUnit = powerOfTwo(stressSize);
  vUnit = ray ? powerOfTwo(stressSize / reference) : sUnit * powerOfTwo(work);
}

void LowerSolve::scale(ConicProgram &program) const
{
  const i64 first = ray ? 1 : 0;   // the first stress column
  if (ray)
    for (i64 at = program.indptr[0]; at < program.indptr[1]; at++) program.data[at] *= vUnit / sUnit;
  else
    for (double &c : program.c) c *= sUnit / vUnit;   // 1 / o_unit
  for (double &b : program.b) b /= sUnit;

  std::vector<double> size((std::size_t)program.nZero, 0.0);
  for (i64 at = program.indptr[first]; at < program.indptr[program.nVariables]; at++)
    if (program.indices[at] < program.nZero)
      size[program.indices[at]] = std::max(size[program.indices[at]], std::fabs(program.data[at]));
  for (double &v : size)
    if (!(v > 0.0)) v = 1.0;
  for (std::size_t at = 0; at < program.data.size(); at++)
    if (program.indices[at] < program.nZero) program.data[at] /= size[program.indices[at]];
  for (i64 i = 0; i < program.nZero; i++) program.b[i] /= size[i];
}

void LowerSolve::restore(std::vector<double> &x) const
{
  for (double &v : x) v *= sUnit;
  if (ray) x[0] *= vUnit / sUnit;
}

double LowerSolve::yield(i64 e, const double *s) const
{
  const Region &region = problem.regions[problem.elementRegion[e]];
  const double a = s[0] - s[1], b = s[1] - s[2], c = s[2] - s[0];
  const double J2 = (a * a + b * b + c * c) / 6.0 + s[3] * s[3] + s[4] * s[4] + s[5] * s[5];
  return std::sqrt(J2) + region.alpha * (s[0] + s[1] + s[2]) - region.k;
}

double LowerSolve::referenceStress(const Candidate &field) const
{
  const double factor = ray ? std::fabs(field.value) : 0.0;
  double size = std::max(largest(field.sigma), largest(problem.t0));
  size = std::max(size, factor * largest(problem.t1));
  for (const Region &region : problem.regions)
    size = std::max({size, region.k, L_ref * (norm(region.b0) + factor * norm(region.b1))});
  double speed = 0.0;
  for (std::size_t f = 0; f < footingArea.size(); f++) {
    // The load on the footing: F0 + value F1, where a restrained component counts as zero. Only `support` has no other than
    // the resultant of the field.
    double R[6];
    for (int c = 0; c < 6; c++) R[c] = ray ? loads.F0[f][c] + field.value * loads.F1[f][c] : field.resultant[6 * f + c];
    size = std::max({size, norm(R) / footingArea[f], norm(R + 3) / (footingArea[f] * L_ref)});
    if (!ray) speed += footingArea[f] * (norm(query.direction[f].data()) + L_ref * norm(query.direction[f].data() + 3));
  }
  if (speed > 0.0) size = std::max(size, std::fabs(field.value) / speed);
  return size;
}

LowerTests LowerSolve::test(const ConicProgram &program, const std::vector<double> &scaled, const std::vector<double> &z,
                            double primalObjective, double dualObjective, const Candidate &field) const
{
  LowerTests out;
  out.sRef = referenceStress(field);
  const double value = std::fabs(field.value) / vUnit;
  out.gapRel = std::fabs(primalObjective - dualObjective) / value;

  // Both sums run over the columns once. A row factor cancels in omega, and so do the units.
  std::vector<double> residual(program.b.begin(), program.b.begin() + program.nZero), size(residual.size());
  for (std::size_t i = 0; i < size.size(); i++) size[i] = std::fabs(residual[i]);
  double open = 0.0;
  for (i64 j = 0; j < program.nVariables; j++) {
    const double d = ray && j == 0 ? value : out.sRef / sUnit;
    double slope = program.c[j];
    for (i64 at = program.indptr[j]; at < program.indptr[j + 1]; at++) {
      const i64 i = program.indices[at];
      const double a = program.data[at];
      if (!z.empty()) slope += a * z[i];
      if (i >= program.nZero) continue;
      residual[i] -= a * scaled[j];
      size[i] += std::fabs(a) * d;
    }
    open += std::fabs(slope * scaled[j]);
  }
  out.gapEst = z.empty() ? std::nan("") : out.gapRel + open / value;
  for (std::size_t i = 0; i < size.size(); i++)
    if (residual[i] != 0.0) out.rEq = std::max(out.rEq, std::fabs(residual[i]) / size[i]);

  out.rCone = -HUGE_VAL;
  for (std::size_t v = 0; v < field.sigma.size() / 6; v++)
    out.rCone = std::max(out.rCone, yield((i64)v / 4, &field.sigma[6 * v]) / out.sRef);
  return out;
}

void LowerSolve::toClearance(ConicProgram &program) const
{
  std::fill(program.c.begin(), program.c.end(), 0.0);
  program.c.push_back(-1.0);
  for (i64 row = program.nZero; row < program.nRows; row += 6) {   // sqrt2 (k - clr - alpha one^T sigma)
    program.indices.push_back(row);
    program.data.push_back(SQRT2);
  }
  program.indices.push_back(program.nRows);
  program.data.push_back(1.0);
  program.indptr.push_back((i64)program.data.size());
  program.b.push_back(stressSize / sUnit);
  program.nVariables++;
  program.nRows++;
  program.nonnegative = 1;
}

InteriorField LowerSolve::interiorOf(const Candidate &solution, const LowerTests &tests, const Candidate &inside,
                                     double sRefInside) const
{
  InteriorField out;
  const double mean = 0.5 * (inside.value + solution.value);
  out.averaged = !(std::fabs(inside.value) > 1e-3 * std::fabs(solution.value));
  if ((out.averaged ? mean : inside.value) == 0.0) out.averaged = !out.averaged;   // a value of zero is refused (4.6)
  out.value = out.averaged ? mean : inside.value;
  out.sigma = inside.sigma;
  if (out.averaged)
    for (std::size_t i = 0; i < out.sigma.size(); i++) out.sigma[i] = 0.5 * (inside.sigma[i] + solution.sigma[i]);

  const double sRef = std::max(tests.sRef, sRefInside), margin = 4e-7 * sRef;
  double worst = -HUGE_VAL;
  for (std::size_t v = 0; v < out.sigma.size() / 6; v++) {
    const double here = yield((i64)v / 4, &solution.sigma[6 * v]), there = yield((i64)v / 4, &out.sigma[6 * v]);
    worst = std::max(worst, there);
    if (here > -margin) out.repairEstimate = std::max(out.repairEstimate, (here + margin) / (here - there));
  }
  out.largestYield = worst / sRef;
  out.clearance = out.value == 0.0 || !(out.largestYield <= -1e-6) ? Clearance::Refused
                  : out.largestYield <= -1e-5                      ? Clearance::Sure
                                                                   : Clearance::Weak;
  return out;
}

}  // namespace ladruno_limit
