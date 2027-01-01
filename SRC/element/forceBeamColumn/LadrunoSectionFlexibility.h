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

// Flexibility of a section for the elements that iterate on their section deformations (#1697).
//
// getSectionFlexibility() inverts the section stiffness and does not say when that fails. Once
// every fibre of a section is on a plateau the stiffness is zero, and what comes back as the
// flexibility is the stiffness itself. The element then takes the section for a rigid one, and
// its unbalance has no energy. Here such a section gets the inverse of ks + 1e-6 ks0 instead,
// so it is soft, as it should be, and the element can find the curvature that the nodes ask for.
// Only the iteration uses this number: the section forces are never changed.
//
// A component that has no stiffness now and had none at the start (an Elastic material of E = 0
// for T, say) is left out of this. It gets the 1e14 that SectionAggregator gives it, and the other
// components get what they would have without it.

#ifndef LadrunoSectionFlexibility_h
#define LadrunoSectionFlexibility_h

#include <math.h>
#include <ID.h>
#include <Matrix.h>
#include <SectionForceDeformation.h>

// is fs the inverse of ks? checked on the diagonal, without the components in `dead`
inline bool ladrunoIsInverse(const Matrix &ks, const Matrix &fs, const ID *dead)
{
  const int n = ks.noRows();
  for (int i = 0; i < n; i++) {
    if (dead != 0 && (*dead)(i) != 0)
      continue;
    double one = 0.0;
    for (int j = 0; j < n; j++)
      one += ks(i,j)*fs(j,i);
    if (!(fabs(one - 1.0) < 1.0e-6))   // also when it is not a number
      return false;
  }
  return true;
}

inline bool ladrunoZeroRow(const Matrix &k, int i)
{
  for (int j = 0; j < k.noCols(); j++)
    if (k(i,j) != 0.0)
      return false;
  return true;
}

inline void ladrunoSectionFlexibility(SectionForceDeformation &section, Matrix &fs)
{
  const double softening = 1.0e-6;   // of the initial stiffness
  const int n = section.getOrder();

  // with a zero row do not ask the section: SectionAggregator prints a line each time
  int zeroRows = 0;
  {
    const Matrix &ks = section.getSectionTangent();
    for (int i = 0; i < n; i++)
      if (ladrunoZeroRow(ks, i))
        zeroRows++;
  }
  if (zeroRows == 0) {
    fs = section.getSectionFlexibility();
    if (ladrunoIsInverse(section.getSectionTangent(), fs, 0))
      return;
  }

  Matrix k(section.getSectionTangent());
  k.addMatrix(1.0, section.getInitialTangent(), softening);

  // the components without any stiffness: row and column are zero, so they are not coupled
  ID dead(n);
  int numDead = 0;
  for (int i = 0; i < n; i++) {
    bool none = ladrunoZeroRow(k, i);
    for (int j = 0; j < n && none; j++)
      if (k(j,i) != 0.0)
        none = false;
    dead(i) = none ? 1 : 0;
    if (none)
      numDead++;
  }

  // nothing else is wrong: as the section has it
  if (numDead > 0 && numDead == zeroRows) {
    fs = section.getSectionFlexibility();
    if (ladrunoIsInverse(section.getSectionTangent(), fs, &dead))
      return;
  }

  for (int i = 0; i < n; i++)
    if (dead(i) != 0)
      k(i,i) = 1.0;   // any number would do, it is replaced below
  Matrix f(n, n);
  if (k.Invert(f) == 0) {
    for (int i = 0; i < n; i++)
      if (dead(i) != 0)
        f(i,i) = 1.0e14;
    fs = f;
  } else
    fs = section.getSectionFlexibility();   // as the section has it
}

#endif
