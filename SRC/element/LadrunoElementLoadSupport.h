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

// Which elements are KNOWN to drop which elemental load types.
//
// ElementalLoad::applyLoad() is void: when an element's addLoad() does not
// know a load type it prints a warning (or not even that) and the load is
// gone, while analyze() still returns 0. The eleLoad command asks here first
// and refuses (3-D -beamUniform, -selfWeight); LadrunoMembrane asks about the frames it sends
// its slab load to (3-D and 2-D). A class or load type with no entry behaves as
// it always did.
//
// To cover another load type, add one row to theDroppedLoads in the .cpp.

#ifndef LadrunoElementLoadSupport_h
#define LadrunoElementLoadSupport_h

#include <classTags.h>   // the LOAD_TAG_* and ELE_TAG_* the callers pass

class Domain;
class ID;

// true when elements of class eleClassTag are known to drop loads of class
// loadClassTag (a LOAD_TAG_*)
bool ladrunoElementDropsLoad(int eleClassTag, int loadClassTag);

// The class name when it does, 0 otherwise. Use it in messages: getClassType()
// is wrong for some of these classes.
const char *ladrunoDroppingClassName(int eleClassTag, int loadClassTag);

// The class name when elements of this class ignore EVERY element load and say
// nothing (addLoad() returns 0), 0 otherwise. Only LadrunoMembrane asks; eleLoad
// does not. Only classes someone could use as a frame are listed.
const char *ladrunoLoadIgnoringClassName(int eleClassTag);

// The element commands that do carry this load, for messages ("" for a load type
// with no row)
const char *ladrunoLoadSupporters(int loadClassTag);

// The same question for the element with this tag in the domain. false when the
// element does not exist (yet, or on this rank): eleLoad keeps its old
// behaviour there.
bool ladrunoElementDropsLoad(Domain &theDomain, int eleTag, int loadClassTag);

// Checks every element BEFORE any load is created, so a refused command adds
// nothing. Prints one error per element that would drop the load (the first 10,
// then how many more); returns 0 when there is none, -1 otherwise.
int ladrunoCheckElementLoad(Domain &theDomain, const ID &eleTags, int loadClassTag);

#endif
