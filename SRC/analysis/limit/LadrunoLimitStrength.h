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
// LadrunoLimitStrength.h -- the strength criteria of the limit-analysis engine (WP-237f; ADR 237 section 7, D4).
//
// A registry of its own, apart from NDMaterial: a criterion has a cone and a support function, and no strain, state or
// tangent. A new criterion is one row of CRITERIA and the case that fills its cone form. `tresca` and `mohr_coulomb`
// need semidefinite cones; they are reserved for P5 and refused (contract 4.1).

#ifndef LadrunoLimitStrength_h
#define LadrunoLimitStrength_h

#include "LadrunoLimitKernel.h"

#include <cmath>
#include <cstddef>
#include <string>

namespace ladruno_limit {

enum class CriterionKind { VonMises, DruckerPrager, Reserved };

struct Criterion {
  const char *name;
  CriterionKind kind;
  bool hasAlpha;
};

const Criterion CRITERIA[] = {
    {"von_mises", CriterionKind::VonMises, false},            // sqrt(J2) - k <= 0
    {"drucker_prager", CriterionKind::DruckerPrager, true},   // sqrt(J2) + alpha I1 - k <= 0
    {"tresca", CriterionKind::Reserved, false},
    {"mohr_coulomb", CriterionKind::Reserved, false},
};

// NULL for a name the contract does not know.
inline const Criterion *findCriterion(const std::string &name)
{
  for (std::size_t i = 0; i < sizeof(CRITERIA) / sizeof(CRITERIA[0]); i++)
    if (name == CRITERIA[i].name) return &CRITERIA[i];
  return NULL;
}

// The cone form of contract 4.2 and 4.3, shared by both bounds:
//   Lower   ( radius - dilation one^T sigma, Q sigma ) in SOC6
//   Upper   d = dilation r one + Q^T z, (r, z) in SOC6, support function = min radius r
struct ConeForm {
  double radius;     // sqrt2 k
  double dilation;   // sqrt2 alpha
};

inline ConeForm coneForm(double k, double alpha)
{
  ConeForm form = {SQRT2 * k, SQRT2 * alpha};
  if (LADRUNO_MUTATE_LIMIT == MUT_WEAKCONE) form.radius *= MUT_CONE_FACTOR;
  return form;
}

// The jump cone of contract 12.2: n . c = tau rho, |c_t| <= rho, dissipation density kJ rho. It exists for
// alpha < 1/sqrt(12); above that the only admissible jump is zero, and from that value on the formulation does not apply.
struct JumpForm {
  double tau;   // 3 alpha / root, root = sqrt(1 - 12 alpha^2)
  double kJ;    // k / root
};

inline bool jumpApplies(double alpha) { return alpha * alpha * 12.0 < 1.0; }

inline JumpForm jumpForm(double k, double alpha)
{
  const double root = std::sqrt(1.0 - 12.0 * alpha * alpha);
  JumpForm form = {3.0 * alpha / root, k / root};
  if (LADRUNO_MUTATE_LIMIT == MUT_WEAKCONE) form.kJ *= MUT_CONE_FACTOR;
  return form;
}

// The dissipation of a strain rate or a jump by the plain formulas of contract 4.3 and 12.2, as its value rule wants them
// (17.4 step 1): WITHOUT a test of the domain. Outside it the true support function is infinite, and with friction this
// number can even be negative. Only the checker decides whether a field is admissible.
inline double dissipationDensity(const ConeForm &form, const double d[6])
{
  if (form.dilation > 0.0) return form.radius * (d[0] + d[1] + d[2]) / (3.0 * form.dilation);   // k theta / (3 alpha)
  double sum = 0.0;   // sqrt2 k |e|, with |e| = |z| and d = Q^T z
  for (int q = 0; q < 5; q++) {
    double z = 0.0;
    for (int c = 0; c < 6; c++) z += CONE_Q[q][c] * d[c] * (c < 3 ? 1.0 : 0.5);   // engineering shear
    sum += z * z;
  }
  return form.radius * std::sqrt(sum);
}

inline double jumpDissipation(const JumpForm &form, double opening, double slip)
{
  return form.tau > 0.0 ? form.kJ * opening / form.tau : form.kJ * slip;   // k o / (3 alpha), or k s
}

}  // namespace ladruno_limit

#endif
