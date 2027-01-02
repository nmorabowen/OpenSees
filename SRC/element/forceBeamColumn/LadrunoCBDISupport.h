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

// What ForceBeamColumnCBDI2d and ForceBeamColumnCBDI3d share (#1698).

#ifndef LadrunoCBDISupport_h
#define LadrunoCBDISupport_h

#include <ID.h>
#include <Matrix.h>
#include <OPS_Globals.h>
#include <SectionForceDeformation.h>

// Adds to K the derivative of N w (rows of the moment) and -N w' (rows of the shear) with respect to the curvatures and
// shear strains of all sections, in one plane. The codes may stand in any order in the section.
inline void
ladrunoAddCBDITerms(Matrix &K, const ID &code, int numSections, double N, double L,
		    const Matrix &ls, const Matrix &lsg, const Matrix &lskp, const Matrix &lsgp,
		    int momentCode, int shearCode, bool withShear)
{
  const int order = code.Size();
  for (int k = 0; k < order; k++) {
    const bool isMoment = code(k) == momentCode;
    if (!isMoment && !(withShear && code(k) == shearCode))
      continue;
    for (int m = 0; m < order; m++) {
      const bool byCurvature = code(m) == momentCode;
      if (!byCurvature && !(withShear && code(m) == shearCode))
	continue;
      for (int i = 0; i < numSections; i++)
	for (int j = 0; j < numSections; j++) {
	  double &Kij = K(order*i+k, order*j+m);
	  if (isMoment)
	    Kij += byCurvature ? ls(i,j)*L*L*N : lsg(i,j)*L*N;
	  else
	    Kij -= byCurvature ? lskp(i,j)*L*N : lsgp(i,j)*N;
	}
    }
  }
}

// The element reads all sections by the codes of the first one, and needs an axial force, a moment per plane and, in
// 3-D, a torque. Says what is missing and returns false when it cannot use the sections.
inline bool
ladrunoCBDISectionsFit(int eleTag, int numSections, int maxNumSections, SectionForceDeformation *const *sections, bool is3d)
{
  if (numSections < 1 || numSections > maxNumSections) {
    opserr << "WARNING forceBeamColumnCBDI/CSBDI " << eleTag << ": " << numSections << " sections, it takes 1 to "
	   << maxNumSections << endln;
    return false;
  }

  const ID first(sections[0]->getType());
  const int needed[4] = {SECTION_RESPONSE_P, SECTION_RESPONSE_MZ, SECTION_RESPONSE_MY, SECTION_RESPONSE_T};
  const char *const names[4] = {"P", "Mz", "My", "T"};
  for (int n = 0; n < (is3d ? 4 : 2); n++) {
    bool found = false;
    for (int j = 0; j < first.Size(); j++)
      found = found || first(j) == needed[n];
    if (!found) {
      opserr << "WARNING forceBeamColumnCBDI/CSBDI " << eleTag << ": section " << sections[0]->getTag() << " has no "
	     << names[n] << endln;
      return false;
    }
  }

  for (int i = 1; i < numSections; i++) {
    const ID &code = sections[i]->getType();
    bool same = code.Size() == first.Size();
    for (int j = 0; same && j < first.Size(); j++)
      same = code(j) == first(j);
    if (!same) {
      opserr << "WARNING forceBeamColumnCBDI/CSBDI " << eleTag << ": sections " << sections[0]->getTag() << " and "
	     << sections[i]->getTag() << " do not have the same forces in the same order (P, Mz, Vy, ...); this element"
	" needs that\n";
      return false;
    }
  }
  return true;
}

#endif
