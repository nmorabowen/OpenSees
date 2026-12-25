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
#include <ID.h>
#include <OPS_Globals.h>

// upstream defines this one in DispBeamColumn3dWithSensitivity.cpp only
#ifndef ELE_TAG_DispBeamColumn3dWithSensitivity
#define ELE_TAG_DispBeamColumn3dWithSensitivity 1110000
#endif

namespace {

struct ElementClass {
  int classTag;
  const char *name;   // not getClassType(): DispBeamColumn3dWithSensitivity
                      // reports itself as "DispBeamColumn3d"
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
};

const DroppedLoad *findLoad(int loadClassTag)
{
  for (const DroppedLoad &load : theDroppedLoads)
    if (load.loadClassTag == loadClassTag)
      return &load;
  return 0;
}

// the class name when this class drops the load, 0 otherwise
const char *findClass(const DroppedLoad &load, int eleClassTag)
{
  for (int i = 0; i < load.numClasses; i++)
    if (load.classes[i].classTag == eleClassTag)
      return load.classes[i].name;
  return 0;
}

} // namespace

bool
ladrunoElementDropsLoad(int eleClassTag, int loadClassTag)
{
  const DroppedLoad *load = findLoad(loadClassTag);
  return load != 0 && findClass(*load, eleClassTag) != 0;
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

  int res = 0;
  for (int i = 0; i < eleTags.Size(); i++) {
    Element *theEle = theDomain.getElement(eleTags(i));
    if (theEle == 0)
      continue;
    const char *name = findClass(*load, theEle->getClassTag());
    if (name == 0)
      continue;
    opserr << "ERROR eleLoad - element " << eleTags(i) << " (" << name
           << ") does not support " << load->what
           << ": the load would have been dropped\n";
    res = -1;
  }
  if (res < 0)
    opserr << "ERROR eleLoad - no load was added by this command. Elements that support it: "
           << load->supported << endln;
  return res;
}
