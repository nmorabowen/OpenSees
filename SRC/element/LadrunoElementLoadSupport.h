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
//
// The elements that do know a partial beam load drop it, without a message, when
// an end lies outside the member (#1619). Whoever makes a Beam2d/3dPartialUniformLoad
// passes its ends through ladrunoCheckLoadSpan (a command) or ladrunoSnapLoadSpan
// (C++) first.

#ifndef LadrunoElementLoadSupport_h
#define LadrunoElementLoadSupport_h

#include <classTags.h>   // the LOAD_TAG_* and ELE_TAG_* the callers pass

#include <string>

class Domain;
class Element;
class ElementalLoad;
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

// The ends of a partial beam load, as fractions of the member's length. An end that
// passes 0 or 1 by up to 1e-9 becomes 0 or 1: what lies off the member is cut off, even
// when that is the whole load. An end on the member becomes 0 or 1 only when that makes
// the load longer by no more than 1e-9 of its own length. aOverL == bOverL (or reversed
// by no more than 1e-9, which becomes equal) is accepted: such a load carries nothing.
// Returns -1, and changes nothing, when an end is farther outside [0, 1], the ends are
// reversed or one is not finite.
int ladrunoSnapLoadSpan(double &aOverL, double &bOverL);

// "aOverL = 0.5, bOverL = 1.1", for messages (opserr would round 1.0000001 to 1)
std::string ladrunoLoadSpanText(double aOverL, double bOverL);

// ladrunoSnapLoadSpan for a command that loads these elements. Prints one error per element
// (the first 10, then how many more) and returns -1 when the ends are refused: call
// it before any load is created.
int ladrunoCheckLoadSpan(Domain &theDomain, const ID &eleTags, double &aOverL, double &bOverL);

// The three below are for a load whose position is a parameter (#1650). The load keeps the value it was given and
// gives the elements the snapped one.

// updateParameter: position = value, 0. When value is off the member by more than 1e-9 or not finite: an error,
// position stays and LADRUNO_PARAMETER_REFUSED comes back. The two ends of a partial load are updated one at a time,
// so an update can pass through a reversed pair: ladrunoLoadSpanApplies judges the pair.
int ladrunoMoveLoad(ElementalLoad &theLoad, const char *name, double &position, double value);

// getData: only ends that are off the member or reversed go through ladrunoSnapLoadSpan. One that is on it stays as
// it is, to the last bit.
inline void ladrunoSpanOnMember(double &aOverL, double &bOverL)
{
  if (aOverL < 0.0 || bOverL > 1.0 || aOverL > bOverL)
    ladrunoSnapLoadSpan(aOverL, bOverL);
}

// applyLoad: false when the ends are off the member, reversed or not finite, so that the load must not go to the
// element. If it carries anything, the Domain then fails the step and an error is printed.
bool ladrunoLoadSpanApplies(ElementalLoad &theLoad, double aOverL, double bOverL, bool carries);

// DDM sensitivity to a parameter of a load on an element that leaves the load out (#1674): warns once per element class
// and load type, and again after a wipe.
void ladrunoWarnLoadSensitivity(Element &theElement, ElementalLoad &theLoad);
void ladrunoForgetLoadSensitivityWarnings();   // Domain::clearAll

#endif
