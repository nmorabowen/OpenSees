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

// See LadrunoBeamLoadSensitivity.h.

#include "LadrunoBeamLoadSensitivity.h"

#include <ElementalLoad.h>
#include <ID.h>
#include <SectionForceDeformation.h>
#include <Vector.h>
#include <classTags.h>

#include <algorithm>

namespace {

typedef ladruno_dual::Dual<1> Real;

const int maxData = 8;   // Beam3dPartialUniformLoad has the most

// getData() and its derivative, without the load factor. Returns the type of the load.
int
readLoad(ElementalLoad &theLoad, double loadFactor, int gradNumber, Real *d)
{
  int type;
  const Vector &data = theLoad.getData(type, loadFactor);
  const int n = std::min(data.Size(), maxData);
  for (int i = 0; i < n; i++)
    d[i] = Real(data(i));
  // may be the same static Vector as data: data has been read by now
  const Vector &sens = theLoad.getSensitivityData(gradNumber);
  for (int i = 0; i < std::min(sens.Size(), n); i++)
    d[i].d[0] = sens(i);
  return type;
}

// One direction of a load on the span: resultant, its share in end J and the fixed-end moments
struct FixedEnd {
  Real total, endJ, M1, M2;
};

// w goes from wa at a to wb at b, as in DispBeamColumn2d::addLoad
FixedEnd
trapezoid(const Real &wa, const Real &wb, const Real &a, const Real &b, double L)
{
  const Real ell = b - a;
  const Real J0 = 0.5*ell*(wa + wb);
  const Real J1 = ell*ell/6.0*(wa + 2.0*wb);
  const Real J2 = ell*ell*ell/12.0*(wa + 3.0*wb);
  const Real J3 = ell*ell*ell*ell/20.0*(wa + 4.0*wb);
  const Real I1 = a*J0 + J1;
  const Real I2 = a*a*J0 + 2.0*a*J1 + J2;
  const Real I3 = a*a*a*J0 + 3.0*a*a*J1 + 3.0*a*J2 + J3;
  FixedEnd f;
  f.total = J0;
  f.endJ = I1/L;
  f.M1 = -I1 + 2.0/L*I2 - I3/(L*L);
  f.M2 = I2/L - I3/(L*L);
  return f;
}

FixedEnd
point(const Real &P, const Real &aOverL, double L)
{
  const Real a = aOverL*L;
  const Real b = L - a;
  FixedEnd f;
  f.total = P;
  f.endJ = P*aOverL;
  f.M1 = -a*b*b*P/(L*L);
  f.M2 = a*a*b*P/(L*L);
  return f;
}

// the fixed-end moments of a member with moment releases, as in ElasticBeam3d::addLoad
void
release(FixedEnd &f, int code)
{
  const Real M1 = f.M1, M2 = f.M2;
  if (code != 0) {
    f.M1 = code == 2 ? M1 - 0.5*M2 : Real(0.0);
    f.M2 = code == 1 ? M2 - 0.5*M1 : Real(0.0);
  }
}

} // namespace

void
LadrunoFixedEndSensitivity::zero()
{
  for (int i = 0; i < 5; i++)
    p0[i] = q0[i] = 0.0;
}

int
LadrunoFixedEndSensitivity::set(ElementalLoad *theLoad, double loadFactor, double L, int releasez, int releasey)
{
  if (theLoad == 0) {
    this->zero();
    return 0;
  }

  Real d[maxData];
  const int type = readLoad(*theLoad, loadFactor, 0, d);   // no load looks at the gradient number
  const Real none(0.0), full(L);
  FixedEnd axial, y, z;   // 0 where a 2-D load has no z

  switch (type) {
  case LOAD_TAG_Beam2dUniformLoad:
    y = trapezoid(d[0], d[0], none, full, L);
    axial = trapezoid(d[1], d[1], none, full, L);
    break;
  case LOAD_TAG_Beam3dUniformLoad:
    y = trapezoid(d[0], d[0], none, full, L);
    z = trapezoid(d[1], d[1], none, full, L);
    axial = trapezoid(d[2], d[2], none, full, L);
    break;
  case LOAD_TAG_Beam2dPartialUniformLoad:
  case LOAD_TAG_Beam3dPartialUniformLoad: {
    const bool in3d = type == LOAD_TAG_Beam3dPartialUniformLoad;
    const Real a = (in3d ? d[3] : d[4])*L;
    const Real b = (in3d ? d[4] : d[5])*L;
    if (b < a || a < 0.0 || b > L)
      return 0;
    if (in3d) {
      y = trapezoid(d[0], d[5], a, b, L);
      z = trapezoid(d[1], d[6], a, b, L);
      axial = trapezoid(d[2], d[7], a, b, L);
    } else {
      y = trapezoid(d[0], d[1], a, b, L);
      axial = trapezoid(d[2], d[3], a, b, L);
    }
    break;
  }
  case LOAD_TAG_Beam2dPointLoad:
    if (d[2] < 0.0 || d[2] > 1.0)
      return 0;
    y = point(d[0], d[2], L);
    axial = point(d[1], d[2], L);
    break;
  case LOAD_TAG_Beam3dPointLoad:
    if (d[3] < 0.0 || d[3] > 1.0)
      return 0;
    y = point(d[0], d[3], L);
    z = point(d[1], d[3], L);
    axial = point(d[2], d[3], L);
    break;
  default:
    return -1;
  }
  release(y, releasez);
  release(z, releasey);

  // the loads are linear in the load factor
  p0[0] -= loadFactor*axial.total.d[0];
  p0[1] -= loadFactor*(y.total - y.endJ).d[0];
  p0[2] -= loadFactor*y.endJ.d[0];
  p0[3] -= loadFactor*(z.total - z.endJ).d[0];
  p0[4] -= loadFactor*z.endJ.d[0];
  q0[0] -= loadFactor*axial.endJ.d[0];
  q0[1] += loadFactor*y.M1.d[0];
  q0[2] += loadFactor*y.M2.d[0];
  q0[3] -= loadFactor*z.M1.d[0];
  q0[4] -= loadFactor*z.M2.d[0];
  return 0;
}

LadrunoPartialLoadSensitivity::LadrunoPartialLoadSensitivity(ElementalLoad &theLoad, double loadFactor, int gradNumber,
							     double length, double dLdh)
  :is3d(false), onSpan(false), L(length)
{
  L.d[0] = dLdh;
  Real d[maxData];
  const int type = readLoad(theLoad, loadFactor, gradNumber, d);
  if (type == LOAD_TAG_Beam3dPartialUniformLoad) {
    is3d = true;
    a = d[3]*L;
    b = d[4]*L;
    wStart[0] = d[2]; wStart[1] = d[0]; wStart[2] = d[1];
    wEnd[0] = d[7];   wEnd[1] = d[5];   wEnd[2] = d[6];
  } else if (type == LOAD_TAG_Beam2dPartialUniformLoad) {
    a = d[4]*L;
    b = d[5]*L;
    wStart[0] = d[2]; wStart[1] = d[0];
    wEnd[0] = d[3];   wEnd[1] = d[1];
  } else
    return;
  for (int i = 0; i < 3; i++) {
    wStart[i] *= Real(loadFactor);
    wEnd[i] *= Real(loadFactor);
  }
  onSpan = !(b < a || a < 0.0 || b > L);
}

Real
LadrunoPartialLoadSensitivity::total(int i) const
{
  return 0.5*(b - a)*(wStart[i] + wEnd[i]);
}

Real
LadrunoPartialLoadSensitivity::shearJ(int i) const
{
  return (a*this->total(i) + (b - a)*(b - a)/6.0*(wStart[i] + 2.0*wEnd[i]))/L;
}

Real
LadrunoPartialLoadSensitivity::shearI(int i) const
{
  return this->total(i) - this->shearJ(i);
}

Real
LadrunoPartialLoadSensitivity::axialForce(const Real &x) const
{
  if (x <= a)
    return this->total(0);
  if (x >= b)
    return Real(0.0);
  const Real s = x - a;
  return this->total(0) - wStart[0]*s - 0.5*(wEnd[0] - wStart[0])/(b - a)*s*s;
}

Real
LadrunoPartialLoadSensitivity::shear(int i, const Real &x) const
{
  if (x <= a)
    return -this->shearI(i);
  if (x >= b)
    return this->shearJ(i);
  const Real s = x - a;
  return -this->shearI(i) + wStart[i]*s + 0.5*(wEnd[i] - wStart[i])/(b - a)*s*s;
}

Real
LadrunoPartialLoadSensitivity::moment(int i, const Real &x) const
{
  if (x <= a)
    return -this->shearI(i)*x;
  if (x >= b)
    return this->shearJ(i)*(x - L);
  const Real s = x - a;
  return -this->shearI(i)*x + 0.5*wStart[i]*s*s + (wEnd[i] - wStart[i])/(b - a)*s*s*s/6.0;
}

void
LadrunoPartialLoadSensitivity::addReactions(double *dp0dh) const
{
  if (!onSpan)
    return;
  dp0dh[0] -= this->total(0).d[0];
  dp0dh[1] -= this->shearI(1).d[0];
  dp0dh[2] -= this->shearJ(1).d[0];
  if (is3d) {
    dp0dh[3] -= this->shearI(2).d[0];
    dp0dh[4] -= this->shearJ(2).d[0];
  }
}

void
LadrunoPartialLoadSensitivity::addSectionForces(Vector &dspdh, const ID &code, double section, double dxdh) const
{
  if (!onSpan)
    return;
  Real x(section);
  x.d[0] = dxdh;
  for (int i = 0; i < dspdh.Size(); i++) {
    switch (code(i)) {
    case SECTION_RESPONSE_P:
      dspdh(i) += this->axialForce(x).d[0];
      break;
    case SECTION_RESPONSE_MZ:
      dspdh(i) += this->moment(1, x).d[0];
      break;
    case SECTION_RESPONSE_VY:
      dspdh(i) += this->shear(1, x).d[0];
      break;
    case SECTION_RESPONSE_MY:
      dspdh(i) -= this->moment(2, x).d[0];
      break;
    case SECTION_RESPONSE_VZ:
      dspdh(i) -= this->shear(2, x).d[0];
      break;
    default:
      break;
    }
  }
}

int
ladrunoForceBeamLoadSensitivity(const ElementalLoad *theLoad, bool partialToo)
{
  if (theLoad == 0)
    return 0;
  switch (theLoad->getClassTag()) {
  case LOAD_TAG_Beam2dUniformLoad:
  case LOAD_TAG_Beam3dUniformLoad:
  case LOAD_TAG_Beam2dPointLoad:
  case LOAD_TAG_Beam3dPointLoad:
    return 0;
  case LOAD_TAG_Beam2dPartialUniformLoad:
  case LOAD_TAG_Beam3dPartialUniformLoad:
    return partialToo ? 0 : -1;
  default:
    return -1;
  }
}
