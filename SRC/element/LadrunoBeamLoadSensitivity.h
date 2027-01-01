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

// The derivative of a beam's element loads with respect to a parameter of one of them, for DDM sensitivity (#1674).
//
// LoadPattern::applyLoadSensitivity() covers nodal loads only, so an element adds the derivative of its own loads in
// getResistingForceSensitivity(). The functions below repeat the formulas of the elements' addLoad(),
// computeReactions() and computeSectionForces() in dual numbers: the loads themselves are not touched.
//
// - Elastic and displacement-based beams keep a LadrunoFixedEndSensitivity. The load fills it when its parameter
//   becomes active (ElementalLoad::ladrunoActivate) and empties it afterwards.
// - Force-based beams hold pointers to their loads and read getSensitivityData() themselves. For a partial load they
//   use LadrunoPartialLoadSensitivity.
//
// A partial load with aOverL == bOverL carries nothing, but its derivative with respect to an end is not 0: it is the
// one-sided one, of a load that gets longer.

#ifndef LadrunoBeamLoadSensitivity_h
#define LadrunoBeamLoadSensitivity_h

#include <LadrunoDual.h>

class ElementalLoad;
class ID;
class Vector;

// Derivative of the reactions p0 and the fixed-end forces q0 in the basic system, in the order of the elements:
// 2-D N, M1, M2 and N, V1, V2 (the other entries stay 0); 3-D with z and y bending, without torsion.
struct LadrunoFixedEndSensitivity {
  double p0[5];
  double q0[5];

  LadrunoFixedEndSensitivity() { this->zero(); }
  void zero();

  // What Element::ladrunoLoadSensitivity() asks for. Adds the derivative of theLoad; 0 clears all. The moment
  // releases are those of the elastic beams: 0 none, 1 end I, 2 end J, 3 both. -1 when the load type is unknown.
  int set(ElementalLoad *theLoad, double loadFactor, double L, int releasez = 0, int releasey = 0);
};

// A partial or trapezoidal -beamUniform load on a force-based beam, 2-D or 3-D. dLdh and dxdh are not 0 when a nodal
// coordinate is the parameter.
class LadrunoPartialLoadSensitivity {
public:
  LadrunoPartialLoadSensitivity(ElementalLoad &theLoad, double loadFactor, int gradNumber, double L, double dLdh);

  void addReactions(double *dp0dh) const;   // 3 entries in 2-D, 5 in 3-D
  void addSectionForces(Vector &dspdh, const ID &code, double x, double dxdh) const;

private:
  typedef ladruno_dual::Dual<1> Real;

  bool is3d;
  bool onSpan;              // false when the ends are reversed or off the member: nothing is applied
  Real L, a, b;
  Real wStart[3], wEnd[3];  // axial, y, z

  Real total(int direction) const;
  Real shearI(int direction) const;
  Real shearJ(int direction) const;
  Real axialForce(const Real &x) const;
  Real shear(int direction, const Real &x) const;
  Real moment(int direction, const Real &x) const;
};

// Element::ladrunoLoadSensitivity() of a force-based beam that reads getSensitivityData() of its uniform and point
// loads, and of its partial loads when partialToo
int ladrunoForceBeamLoadSensitivity(const ElementalLoad *theLoad, bool partialToo);

#endif
