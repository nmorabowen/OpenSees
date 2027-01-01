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

#ifndef LadrunoSectionFlexibility_h
#define LadrunoSectionFlexibility_h

#include <math.h>
#include <Matrix.h>
#include <SectionForceDeformation.h>

inline void ladrunoSectionFlexibility(SectionForceDeformation &section, Matrix &fs)
{
  const double softening = 1.0e-6;   // of the initial stiffness
  const int n = section.getOrder();

  // a component without any stiffness: do not ask, SectionAggregator prints a line each time
  bool inverse = true;
  {
    const Matrix &ks = section.getSectionTangent();
    for (int i = 0; i < n && inverse; i++) {
      inverse = false;
      for (int j = 0; j < n; j++)
        if (ks(i,j) != 0.0)
          inverse = true;
    }
  }

  if (inverse) {
    fs = section.getSectionFlexibility();
    const Matrix &ks = section.getSectionTangent();
    for (int i = 0; i < n; i++) {
      double one = 0.0;
      for (int j = 0; j < n; j++)
        one += ks(i,j)*fs(j,i);
      if (!(fabs(one - 1.0) < 1.0e-6))   // also when it is not a number
        inverse = false;
    }
  }
  if (inverse)
    return;

  Matrix k(section.getSectionTangent());
  k.addMatrix(1.0, section.getInitialTangent(), softening);
  Matrix f(n, n);
  if (k.Invert(f) == 0)
    fs = f;
  else
    fs = section.getSectionFlexibility();   // no initial stiffness either: as the section has it
}

#endif
