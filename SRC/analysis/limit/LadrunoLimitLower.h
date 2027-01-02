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
// LadrunoLimitLower.h -- what the engine does around the plain solve of a Lower (WP-237f part 2): the units and row factors of
// Ladruno_implementation/237f_solve_steps.md 4.3, its own tests of a field (4.5), and the program and the choice of the
// interior field that the checker may need (4.6). The dead loads stay in the program; taking them out (4.2) comes later.
//
// The tests only decide whether another attempt is worth its time. They certify nothing.

#ifndef LadrunoLimitLower_h
#define LadrunoLimitLower_h

#include "LadrunoLimitAssembler.h"
#include "LadrunoLimitProblem.h"

#include <vector>

namespace ladruno_limit {

struct LowerTests {
  double gapRel = 0.0;   // the solver's own gap, as a part of the value
  double gapEst = 0.0;   // ... and what an inexact dual may hide; not a number when the solver gave no dual
  double rEq = 0.0;      // omega of contract 17.1 at this field
  double rCone = 0.0;    // the largest g(sigma) / S_ref
  double sRef = 0.0;     // S_ref of contract 17.7 at this field
};

enum class Clearance { Sure, Weak, Refused };

struct InteriorField {
  std::vector<double> sigma;
  double value = 0.0;
  bool averaged = false;         // the mean with the solution
  double largestYield = 0.0;     // g / S_ref at its worst vertex
  double repairEstimate = 0.0;   // mu_est
  Clearance clearance = Clearance::Refused;
};

class LowerSolve
{
public:
  LowerSolve(const Problem &problem, const Query &query);

  // The checker has the zero field as interior field only when there is no fixed load and every strength is positive.
  bool needsInterior() const { return interiorNeeded; }
  // False with neither strength nor fixed load: then no stress gives the clearance program its scale.
  bool hasStress() const { return stressSize > 0.0; }

  // In place: the units, then the equality rows divided by their largest stress coefficient.
  void scale(ConicProgram &program) const;
  // A solution of the scaled program in the units of the problem. Exact, because the units are powers of two.
  void restore(std::vector<double> &x) const;

  // `scaled` solves `program`, with the dual z and the two objectives as the solver gave them; `field` is made of it.
  LowerTests test(const ConicProgram &program, const std::vector<double> &scaled, const std::vector<double> &z,
                  double primalObjective, double dualObjective, const Candidate &field) const;

  // The scaled program of a solve becomes the clearance program of 4.6: one more column at the end, the clearance, and one
  // more row, its upper limit.
  void toClearance(ConicProgram &program) const;

  // The interior field that the field `inside` of the clearance program gives for `solution`.
  InteriorField interiorOf(const Candidate &solution, const LowerTests &tests, const Candidate &inside, double sRefInside) const;

  double stressUnit() const { return sUnit; }
  double valueUnit() const { return vUnit; }   // l_unit, or s_unit o_unit for support

private:
  double yield(i64 e, const double *sigma) const;
  double referenceStress(const Candidate &field) const;

  const Problem &problem;
  const Query &query;
  const bool ray;
  bool interiorNeeded = false;
  double stressSize = 0.0;   // s_unit before rounding, which is also cap_L
  double sUnit = 1.0, vUnit = 1.0;
  double L_ref = 0.0;
  const FootingLoads loads;
  std::vector<double> footingArea;
};

}  // namespace ladruno_limit

#endif
