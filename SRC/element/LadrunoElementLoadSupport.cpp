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

// See LadrunoElementLoadSupport.h.

#include "LadrunoElementLoadSupport.h"

#include <Domain.h>
#include <Element.h>
#include <ElementalLoad.h>
#include <ID.h>
#include <OPS_Globals.h>
#include <Parameter.h>

#include <algorithm>
#include <cstdio>
#include <set>
#include <utility>

// upstream defines these two in DispBeamColumn[23]dWithSensitivity.cpp only
#ifndef ELE_TAG_DispBeamColumn2dWithSensitivity
#define ELE_TAG_DispBeamColumn2dWithSensitivity 102030
#endif
#ifndef ELE_TAG_DispBeamColumn3dWithSensitivity
#define ELE_TAG_DispBeamColumn3dWithSensitivity 1110000
#endif
// elastic2dGNL and inelastic2dYS01/02/03 are all built with class tag -1
#define ELE_TAG_UpdatedLagrangianBeam2D -1

namespace {

struct ElementClass {
  int classTag;
  const char *name;   // not getClassType(): DispBeamColumn3dWithSensitivity
                      // reports itself as "DispBeamColumn3d"
  const char *instead;  // what to use for this class, for messages; may be left out
};

// addLoad() handles LOAD_TAG_Beam3dUniformLoad but not
// LOAD_TAG_Beam3dPartialUniformLoad. tests/test_eleload_refuse_dropped_partial.py
// compares this list with the element sources: when an element learns the
// partial load, delete its line.
const ElementClass noBeam3dPartial[] = {
  {ELE_TAG_CatenaryCable, "CatenaryCable"},
  {ELE_TAG_ComponentElement3d, "ComponentElement3d"},
  {ELE_TAG_CurvedPipe, "CurvedPipe"},
  {ELE_TAG_DispBeamColumn3dID, "DispBeamColumn3dID"},
  {ELE_TAG_DispBeamColumn3dThermal, "DispBeamColumn3dThermal"},
  {ELE_TAG_DispBeamColumn3dWithSensitivity, "DispBeamColumn3dWithSensitivity"},
  {ELE_TAG_DispBeamColumnAsym3d, "DispBeamColumnAsym3d"},
  {ELE_TAG_DispBeamColumnNL3d, "DispBeamColumnNL3d"},
  {ELE_TAG_DispBeamColumnWarping3d, "DispBeamColumnWarping3d"},
  {ELE_TAG_ElasticBeamWarping3d, "ElasticBeamWarping3d"},
  {ELE_TAG_ElasticForceBeamColumn3d, "ElasticForceBeamColumn3d"},
  {ELE_TAG_LadrunoMembrane, "LadrunoMembrane"},
  {ELE_TAG_MixedBeamColumn3d, "MixedBeamColumn3d"},
  {ELE_TAG_MixedBeamColumnAsym3d, "MixedBeamColumnAsym3d"},
  {ELE_TAG_Pipe, "Pipe"},
  {ELE_TAG_TimoshenkoBeamColumn3d, "TimoshenkoBeamColumn3d"},
};

// The same for LOAD_TAG_Beam2dUniformLoad and LOAD_TAG_Beam2dPartialUniformLoad.
// Only LadrunoMembrane asks; the 2-D eleLoad command does not. BeamColumnwLHNMYS
// drops the load too but cannot be listed: it is built with the class tag of
// ElasticBeam2d, which carries it. Its addLoad() returns -1.
const ElementClass noBeam2dPartial[] = {
  {ELE_TAG_AxEqDispBeamColumn2d, "AxEqDispBeamColumn2d"},
  {ELE_TAG_ComponentElement2d, "ComponentElement2d"},
  {ELE_TAG_DispBeamColumn2dInt, "DispBeamColumn2dInt"},
  {ELE_TAG_DispBeamColumn2dThermal, "DispBeamColumn2dThermal"},
  {ELE_TAG_DispBeamColumn2dWithSensitivity, "DispBeamColumn2dWithSensitivity"},
  {ELE_TAG_DispBeamColumnNL2d, "DispBeamColumnNL2d"},
  {ELE_TAG_ElasticForceBeamColumn2d, "ElasticForceBeamColumn2d"},
  {ELE_TAG_ElasticForceBeamColumnWarping2d, "ElasticForceBeamColumnWarping2d"},
  {ELE_TAG_ForceBeamColumn2dThermal, "ForceBeamColumn2dThermal"},
  {ELE_TAG_ForceBeamColumnCBDI2d, "ForceBeamColumnCBDI2d"},
  {ELE_TAG_ForceBeamColumnWarping2d, "ForceBeamColumnWarping2d"},
  {ELE_TAG_LadrunoMembrane, "LadrunoMembrane"},
  {ELE_TAG_MixedBeamColumn2d, "MixedBeamColumn2d"},
  {ELE_TAG_ModElasticBeam2d, "ModElasticBeam2d"},
  {ELE_TAG_TimoshenkoBeamColumn2d, "TimoshenkoBeamColumn2d"},
};

// No addLoad(ElementalLoad *, double) of their own: Element::addLoad returns 0
// and the load is gone. See ladrunoLoadIgnoringClassName().
const ElementClass ignoresEveryLoad[] = {
  {ELE_TAG_BeamGT, "BeamGT"},
  {ELE_TAG_GradientInelasticBeamColumn2d, "GradientInelasticBeamColumn2d"},
  {ELE_TAG_GradientInelasticBeamColumn3d, "GradientInelasticBeamColumn3d"},
};

// LOAD_TAG_SelfWeight: the element has a mass density (per length, area or volume,
// its own or its material's) and addLoad() does not apply the load. Elements with
// no density (zeroLength, links, bearings, joints, contact, boundaries...) are NOT
// here: nothing is lost there, and a script may load a whole -range. ElasticBeam2d
// also stands for BeamColumnwLHNMYS, which is built with its tag.
// tests/test_eleload_refuse_dropped_selfweight.py sorts every element class of the
// sources into: applies it, listed here, or no density.
const char useBeamUniform[] =
  "use -beamUniform with the weight per length (rho*A*g) in the element's local axes";
const char useCableUniform[] =
  "use -beamUniform wx wy wz with the weight per unstretched length in GLOBAL axes";
const char useNodalLoads[] = "put the element's weight on its nodes with the load command";
const char useOwnBodyForce[] = "use the element's own body force arguments";
const char useMpmGravity[] = "use mpm gravity";

const ElementClass noSelfWeight[] = {
  {ELE_TAG_Actuator, "Actuator", useNodalLoads},
  {ELE_TAG_ActuatorCorot, "ActuatorCorot", useNodalLoads},
  {ELE_TAG_ASDShellQ4, "ASDShellQ4", useNodalLoads},
  {ELE_TAG_ASDShellT3, "ASDShellT3", useNodalLoads},
  {ELE_TAG_CatenaryCable, "CatenaryCable", useCableUniform},
  {ELE_TAG_ComponentElement2d, "ComponentElement2d", useBeamUniform},
  {ELE_TAG_ComponentElement3d, "ComponentElement3d", useBeamUniform},
  {ELE_TAG_ConstantPressureVolumeQuad, "ConstantPressureVolumeQuad", useNodalLoads},
  {ELE_TAG_CorotTruss, "CorotTruss", useNodalLoads},
  {ELE_TAG_CorotTruss2, "CorotTruss2", useNodalLoads},
  {ELE_TAG_CorotTrussSection, "CorotTrussSection", useNodalLoads},
  {ELE_TAG_CurvedPipe, "CurvedPipe", useBeamUniform},
  {ELE_TAG_DispBeamColumn2d, "DispBeamColumn2d", useBeamUniform},
  {ELE_TAG_DispBeamColumn2dInt, "DispBeamColumn2dInt", useBeamUniform},
  {ELE_TAG_DispBeamColumn2dThermal, "DispBeamColumn2dThermal", useBeamUniform},
  {ELE_TAG_DispBeamColumn2dWithSensitivity, "DispBeamColumn2dWithSensitivity", useBeamUniform},
  {ELE_TAG_DispBeamColumn3d, "DispBeamColumn3d", useBeamUniform},
  {ELE_TAG_DispBeamColumn3dID, "DispBeamColumn3dID", useBeamUniform},
  {ELE_TAG_DispBeamColumn3dThermal, "DispBeamColumn3dThermal", useBeamUniform},
  {ELE_TAG_DispBeamColumn3dWithSensitivity, "DispBeamColumn3dWithSensitivity", useBeamUniform},
  {ELE_TAG_DispBeamColumnAsym3d, "DispBeamColumnAsym3d", useBeamUniform},
  {ELE_TAG_DispBeamColumnNL2d, "DispBeamColumnNL2d", useBeamUniform},
  {ELE_TAG_DispBeamColumnNL3d, "DispBeamColumnNL3d", useBeamUniform},
  {ELE_TAG_DispBeamColumnWarping3d, "DispBeamColumnWarping3d", useNodalLoads},
  {ELE_TAG_E_SFI, "E_SFI", useNodalLoads},
  {ELE_TAG_E_SFI_MVLEM_3D, "E_SFI_MVLEM_3D", useNodalLoads},
  {ELE_TAG_ElasticBeam2d, "ElasticBeam2d", useBeamUniform},
  {ELE_TAG_ElasticBeam3d, "ElasticBeam3d", useBeamUniform},
  {ELE_TAG_ElasticBeamWarping3d, "ElasticBeamWarping3d", useNodalLoads},
  {ELE_TAG_ElasticForceBeamColumn2d, "ElasticForceBeamColumn2d", useBeamUniform},
  {ELE_TAG_ElasticForceBeamColumn3d, "ElasticForceBeamColumn3d", useBeamUniform},
  {ELE_TAG_ElasticForceBeamColumnWarping2d, "ElasticForceBeamColumnWarping2d", useBeamUniform},
  {ELE_TAG_ElasticTimoshenkoBeam2d, "ElasticTimoshenkoBeam2d", useBeamUniform},
  {ELE_TAG_ElasticTimoshenkoBeam3d, "ElasticTimoshenkoBeam3d", useBeamUniform},
  {ELE_TAG_EnhancedQuad, "EnhancedQuad", useNodalLoads},
  {ELE_TAG_ForceBeamColumn2d, "ForceBeamColumn2d", useBeamUniform},
  {ELE_TAG_ForceBeamColumn2dThermal, "ForceBeamColumn2dThermal", useBeamUniform},
  {ELE_TAG_ForceBeamColumn3d, "ForceBeamColumn3d", useBeamUniform},
  {ELE_TAG_ForceBeamColumn3dThermal, "ForceBeamColumn3dThermal", useBeamUniform},
  {ELE_TAG_ForceBeamColumnCBDI2d, "ForceBeamColumnCBDI2d", useBeamUniform},
  {ELE_TAG_ForceBeamColumnCBDI3d, "ForceBeamColumnCBDI3d", useBeamUniform},
  {ELE_TAG_ForceBeamColumnWarping2d, "ForceBeamColumnWarping2d", useBeamUniform},
  {ELE_TAG_LadrunoDispBeamColumn2d, "LadrunoDispBeamColumn2d", useBeamUniform},
  {ELE_TAG_LadrunoDispBeamColumn3d, "LadrunoDispBeamColumn3d", useBeamUniform},
  {ELE_TAG_LadrunoForceBeamColumn2d, "LadrunoForceBeamColumn2d", useBeamUniform},
  {ELE_TAG_LadrunoForceBeamColumn3d, "LadrunoForceBeamColumn3d", useBeamUniform},
  {ELE_TAG_LadrunoIMKBeam, "LadrunoIMKBeam", useBeamUniform},
  {ELE_TAG_LadrunoIMKBeam2d, "LadrunoIMKBeam2d", useBeamUniform},
  {ELE_TAG_LadrunoMPMPoint, "LadrunoMPMPoint", useMpmGravity},
  {ELE_TAG_LadrunoSolidShell, "LadrunoSolidShell", useNodalLoads},
  {ELE_TAG_MEFI, "MEFI", useNodalLoads},
  {ELE_TAG_MINI, "MINI", useOwnBodyForce},
  {ELE_TAG_MixedBeamColumn2d, "MixedBeamColumn2d", useBeamUniform},
  {ELE_TAG_MixedBeamColumn3d, "MixedBeamColumn3d", useBeamUniform},
  {ELE_TAG_MixedBeamColumnAsym3d, "MixedBeamColumnAsym3d", useBeamUniform},
  {ELE_TAG_ModElasticBeam2d, "ModElasticBeam2d", useBeamUniform},
  {ELE_TAG_ModElasticBeam3d, "ModElasticBeam3d", useBeamUniform},
  {ELE_TAG_MVLEM, "MVLEM", useNodalLoads},
  {ELE_TAG_MVLEM_3D, "MVLEM_3D", useNodalLoads},
  {ELE_TAG_N4BiaxialTruss, "N4BiaxialTruss", useNodalLoads},
  {ELE_TAG_NineNodeMixedQuad, "NineNodeMixedQuad", useNodalLoads},
  {ELE_TAG_PFEMElement2D, "PFEMElement2D", useOwnBodyForce},
  {ELE_TAG_PFEMElement2DBubble, "PFEMElement2DBubble", useOwnBodyForce},
  {ELE_TAG_PFEMElement2DCompressible, "PFEMElement2DCompressible", useOwnBodyForce},
  {ELE_TAG_PFEMElement2DFIC, "PFEMElement2DFIC", useOwnBodyForce},
  {ELE_TAG_PFEMElement2Dmini, "PFEMElement2Dmini", useOwnBodyForce},
  {ELE_TAG_PFEMElement2DQuasi, "PFEMElement2DQuasi", useOwnBodyForce},
  {ELE_TAG_PFEMElement3D, "PFEMElement3D", useOwnBodyForce},
  {ELE_TAG_PFEMElement3DBubble, "PFEMElement3DBubble", useOwnBodyForce},
  {ELE_TAG_Pipe, "Pipe", useBeamUniform},
  {ELE_TAG_SFI_MVLEM, "SFI_MVLEM", useNodalLoads},
  {ELE_TAG_SFI_MVLEM_3D, "SFI_MVLEM_3D", useNodalLoads},
  {ELE_TAG_ShellDKGQ, "ShellDKGQ", useNodalLoads},
  {ELE_TAG_ShellMITC4Thermal, "ShellMITC4Thermal", useNodalLoads},
  {ELE_TAG_ShellMITC9, "ShellMITC9", useNodalLoads},
  {ELE_TAG_ShellNLDKGQ, "ShellNLDKGQ", useNodalLoads},
  {ELE_TAG_ShellNLDKGQThermal, "ShellNLDKGQThermal", useNodalLoads},
  {ELE_TAG_ShellNLDKGT, "ShellNLDKGT", useNodalLoads},
  {ELE_TAG_ShellNLDKGTThermal, "ShellNLDKGTThermal", useNodalLoads},
  {ELE_TAG_TaylorHood2D, "TaylorHood2D", useOwnBodyForce},
  {ELE_TAG_TimoshenkoBeamColumn2d, "TimoshenkoBeamColumn2d", useBeamUniform},
  {ELE_TAG_TimoshenkoBeamColumn3d, "TimoshenkoBeamColumn3d", useBeamUniform},
  {ELE_TAG_Truss, "Truss", useNodalLoads},
  {ELE_TAG_Truss2, "Truss2", useNodalLoads},
  {ELE_TAG_TrussSection, "TrussSection", useNodalLoads},
  {ELE_TAG_UpdatedLagrangianBeam2D, "UpdatedLagrangianBeam2D", useNodalLoads},
};

struct DroppedLoad {
  int loadClassTag;
  const char *what;        // the load, as the user wrote it
  const char *supported;   // where it does work
  const ElementClass *classes;
  int numClasses;
};

template <int N>
constexpr int count(const ElementClass (&)[N]) { return N; }

const DroppedLoad theDroppedLoads[] = {
  {LOAD_TAG_Beam3dPartialUniformLoad,
   "a trapezoidal or partial-span -beamUniform load (ndm 3)",
   "elasticBeamColumn, ElasticTimoshenkoBeam, dispBeamColumn, forceBeamColumn, "
   "LadrunoDispBeamColumn, LadrunoForceBeamColumn, LadrunoIMKBeam",
   noBeam3dPartial, count(noBeam3dPartial)},
  {LOAD_TAG_Beam2dPartialUniformLoad,
   "a trapezoidal or partial-span -beamUniform load (ndm 2)",
   "elasticBeamColumn, ElasticTimoshenkoBeam, dispBeamColumn, forceBeamColumn, "
   "LadrunoDispBeamColumn, LadrunoForceBeamColumn, LadrunoIMKBeam",
   noBeam2dPartial, count(noBeam2dPartial)},
  {LOAD_TAG_SelfWeight,
   "a -selfWeight load",
   "the quad, triangle, brick, tetrahedron and u-p elements that take their own body "
   "force (the load scales it), LadrunoMembrane",
   noSelfWeight, count(noSelfWeight)},
};

const int maxErrorLines = 10;   // of ladrunoCheckElementLoad and ladrunoCheckLoadSpan

// Far above the round-off of dividing or adding up lengths (1e-16 to 1e-13), far below
// a position someone means: 1e-8 m on a 10 m member. Cutting this much off a uniform
// load changes it by 1e-9 of its full-span resultant.
const double spanTolerance = 1.0e-9;

bool onMember(double x)   // false for a NaN
{
  return x >= -spanTolerance && x <= 1.0 + spanTolerance;
}

const DroppedLoad *findLoad(int loadClassTag)
{
  for (const DroppedLoad &load : theDroppedLoads)
    if (load.loadClassTag == loadClassTag)
      return &load;
  return 0;
}

// the entry of this class when it drops the load, 0 otherwise
const ElementClass *findClass(const DroppedLoad &load, int eleClassTag)
{
  for (int i = 0; i < load.numClasses; i++)
    if (load.classes[i].classTag == eleClassTag)
      return &load.classes[i];
  return 0;
}

} // namespace

const char *
ladrunoDroppingClassName(int eleClassTag, int loadClassTag)
{
  const DroppedLoad *load = findLoad(loadClassTag);
  const ElementClass *entry = load != 0 ? findClass(*load, eleClassTag) : 0;
  return entry != 0 ? entry->name : 0;
}

const char *
ladrunoLoadIgnoringClassName(int eleClassTag)
{
  for (const ElementClass &c : ignoresEveryLoad)
    if (c.classTag == eleClassTag)
      return c.name;
  return 0;
}

const char *
ladrunoLoadSupporters(int loadClassTag)
{
  const DroppedLoad *load = findLoad(loadClassTag);
  return load != 0 ? load->supported : "";
}

bool
ladrunoElementDropsLoad(int eleClassTag, int loadClassTag)
{
  return ladrunoDroppingClassName(eleClassTag, loadClassTag) != 0;
}

bool
ladrunoElementDropsLoad(Domain &theDomain, int eleTag, int loadClassTag)
{
  Element *theEle = theDomain.getElement(eleTag);
  return theEle != 0 && ladrunoElementDropsLoad(theEle->getClassTag(), loadClassTag);
}

int
ladrunoCheckElementLoad(Domain &theDomain, const ID &eleTags, int loadClassTag)
{
  const DroppedLoad *load = findLoad(loadClassTag);
  if (load == 0)
    return 0;

  int numDropped = 0;
  for (int i = 0; i < eleTags.Size(); i++) {
    Element *theEle = theDomain.getElement(eleTags(i));
    if (theEle == 0)
      continue;
    const ElementClass *entry = findClass(*load, theEle->getClassTag());
    if (entry == 0)
      continue;
    if (++numDropped > maxErrorLines)
      continue;
    opserr << "ERROR eleLoad - element " << eleTags(i) << " (" << entry->name
           << ") does not support " << load->what
           << ": the load would have been dropped";
    if (entry->instead != 0)
      opserr << "; " << entry->instead;
    opserr << "\n";
  }
  if (numDropped == 0)
    return 0;
  if (numDropped > maxErrorLines)
    opserr << "ERROR eleLoad - ... and " << numDropped - maxErrorLines << " more elements\n";
  opserr << "ERROR eleLoad - no load was added by this command. Elements that support it: "
         << load->supported << endln;
  return -1;
}

int
ladrunoSnapLoadSpan(double &aOverL, double &bOverL)
{
  if (!onMember(aOverL) || !onMember(bOverL) || aOverL - bOverL > spanTolerance)
    return -1;

  double a = std::min(std::max(aOverL, 0.0), 1.0);
  double b = std::max(std::min(std::max(bOverL, 0.0), 1.0), a);
  // Measured against the load, not the member: a fixed distance would stretch a short
  // load next to the end, and its resultant with it
  const double reach = spanTolerance * (b - a);
  aOverL = a <= reach ? 0.0 : a;
  bOverL = 1.0 - b <= reach ? 1.0 : b;
  return 0;
}

std::string
ladrunoLoadSpanText(double aOverL, double bOverL)
{
  char text[80];
  std::snprintf(text, sizeof(text), "aOverL = %.12g, bOverL = %.12g", aOverL, bOverL);
  return text;
}

int
ladrunoCheckLoadSpan(Domain &theDomain, const ID &eleTags, double &aOverL, double &bOverL)
{
  if (ladrunoSnapLoadSpan(aOverL, bOverL) == 0)
    return 0;

  const std::string span = ladrunoLoadSpanText(aOverL, bOverL);
  const int numElements = eleTags.Size();
  for (int i = 0; i < numElements && i < maxErrorLines; i++) {
    opserr << "ERROR eleLoad - element " << eleTags(i);
    Element *theEle = theDomain.getElement(eleTags(i));
    if (theEle != 0)
      opserr << " (" << theEle->getClassType() << ")";
    opserr << ": the ends of the -beamUniform load are not on the member: " << span.c_str() << "\n";
  }
  if (numElements > maxErrorLines)
    opserr << "ERROR eleLoad - ... and " << numElements - maxErrorLines << " more elements\n";
  opserr << "ERROR eleLoad - no load was added by this command. -beamUniform wants "
         << "0 <= aOverL <= bOverL <= 1, got " << span.c_str() << endln;
  return -1;
}

int
ladrunoMoveLoad(ElementalLoad &theLoad, const char *name, double &position, double value)
{
  if (onMember(value)) {
    position = value;
    return 0;
  }
  char text[40];
  std::snprintf(text, sizeof(text), "%.12g", value);
  opserr << "ERROR updateParameter - load on element " << theLoad.getElementTag() << " in load pattern "
         << theLoad.getLoadPatternTag() << ": " << name << " = " << text
         << " is not on the member (0 to 1)" << endln;
  return LADRUNO_PARAMETER_REFUSED;
}

bool
ladrunoLoadSpanApplies(ElementalLoad &theLoad, double aOverL, double bOverL, bool carries)
{
  double a = aOverL, b = bOverL;
  if (ladrunoSnapLoadSpan(a, b) == 0)
    return true;
  Domain *theDomain = theLoad.getDomain();
  if (carries && theDomain != 0 && theDomain->ladrunoLoadNotApplied())
    opserr << "ERROR load pattern " << theLoad.getLoadPatternTag() << " - the -beamUniform load on element "
           << theLoad.getElementTag() << " cannot be applied, it wants 0 <= aOverL <= bOverL <= 1 and has "
           << ladrunoLoadSpanText(aOverL, bOverL).c_str() << ". The analysis step fails." << endln;
  return false;
}

namespace {

std::set<std::pair<int, int> > &warnedLoadSensitivity()   // element and load class tags
{
  // never destroyed: the destructor of the global Domain comes here when the program ends
  static std::set<std::pair<int, int> > &warned = *new std::set<std::pair<int, int> >;
  return warned;
}

const char *loadCommand(int loadClassTag)
{
  switch (loadClassTag) {
  case LOAD_TAG_Beam2dUniformLoad:
  case LOAD_TAG_Beam3dUniformLoad:
    return "-beamUniform";
  case LOAD_TAG_Beam2dPartialUniformLoad:
  case LOAD_TAG_Beam3dPartialUniformLoad:
    return "partial or trapezoidal -beamUniform";
  case LOAD_TAG_Beam2dPointLoad:
  case LOAD_TAG_Beam3dPointLoad:
    return "-beamPoint";
  default:
    return "element";
  }
}

} // namespace

void
ladrunoWarnLoadSensitivity(Element &theElement, ElementalLoad &theLoad)
{
  if (!warnedLoadSensitivity().insert(std::make_pair(theElement.getClassTag(), theLoad.getClassTag())).second)
    return;
  opserr << "WARNING sensitivity - a parameter belongs to the " << loadCommand(theLoad.getClassTag())
         << " load on element " << theElement.getTag() << " (" << theElement.getClassType() << ") in load pattern "
         << theLoad.getLoadPatternTag() << ", and this element does not compute the derivative of that load. "
         << "The sensitivities to this parameter are wrong, in most elements 0. Elements that compute it: "
         << "elasticBeamColumn, dispBeamColumn, forceBeamColumn, LadrunoForceBeamColumn. Printed once per element "
         << "class and load type." << endln;
}

void
ladrunoForgetLoadSensitivityWarnings()
{
  warnedLoadSensitivity().clear();
}
