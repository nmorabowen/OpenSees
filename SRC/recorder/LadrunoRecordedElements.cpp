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

// Ladruno (issue 1389): see LadrunoRecordedElements.h

#include <LadrunoRecordedElements.h>

#include <limits>
#include <set>

#include <Element.h>
#include <OPS_Globals.h>
#include <Response.h>
#include <Vector.h>

void
LadrunoRecordedElements::start(const Domain &theDomain)
{
  entries.clear();
  lastRemoved.clear();
  generation = theDomain.ladrunoElementGeneration();
}

void
LadrunoRecordedElements::set(int i, const Element *theEle, int numColumns)
{
  const Entry none = {0, 0ULL, 0, false};
  if (i >= (int)entries.size())
    entries.resize(i+1, none);

  entries[i].tag = theEle->getTag();
  entries[i].serial = theEle->getLadrunoSerial();
  entries[i].columns = numColumns;
  entries[i].removed = false;
}

const std::vector<int> &
LadrunoRecordedElements::newlyRemoved(Domain &theDomain, const char *recorder,
				      int recorderTag, const char *columns)
{
  lastRemoved.clear();
  generation = theDomain.ladrunoElementGeneration();

  std::set<unsigned long long> told;   // an element can have several entries

  for (int i = 0; i < (int)entries.size(); i++) {
    Entry &e = entries[i];
    if (e.serial == 0ULL || e.removed)
      continue;

    Element *now = theDomain.getElement(e.tag);
    if (now != 0 && now->getLadrunoSerial() == e.serial)
      continue;

    e.removed = true;
    lastRemoved.push_back(i);
    if (told.insert(e.serial).second)
      opserr << "WARNING recorder " << recorder << " (tag " << recorderTag << "): element "
	     << e.tag << " was removed; its columns " << columns
	     << ". A new element with this tag needs a new recorder\n";
  }

  return lastRemoved;
}

int
LadrunoRecordedElements::drop(Domain &theDomain, Response **theResponses,
			      const char *recorder, int recorderTag, const char *columns)
{
  const std::vector<int> &gone = this->newlyRemoved(theDomain, recorder, recorderTag, columns);

  for (size_t k = 0; k < gone.size(); k++) {
    delete theResponses[gone[k]];   // does not touch the element
    theResponses[gone[k]] = 0;
  }

  return (int)gone.size();
}

int
LadrunoRecordedElements::fill(int i, Vector &row, int loc) const
{
  if (this->isRemoved(i))
    for (int j = 0; j < entries[i].columns; j++)
      row(loc++) = noValue();
  return loc;
}

double
LadrunoRecordedElements::noValue(void)
{
  return std::numeric_limits<double>::quiet_NaN();
}
