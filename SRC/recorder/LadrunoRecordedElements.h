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

#ifndef LadrunoRecordedElements_h
#define LadrunoRecordedElements_h

// Ladruno (issue 1389): the elements that a recorder took its Response objects from.
//
// A Response points into the element that made it. When that element leaves the Domain it
// is deleted, and the next getResponse() reads freed memory. No recorder is told: the
// Domain never calls Recorder::domainChanged(), and hasDomainChanged() speaks only at the
// next analysis step, while a recorder can be asked before that (the command `record`).
//
// So a recorder keeps this list beside its Response objects, one entry for each, filled
// where it asks the elements for them. At each record() it compares one integer
// (outOfDate) and, only when an element was added or removed since, calls drop(). An
// element is known by the serial number that the Domain gives to each object it takes in,
// not by its tag: a new element with the tag of a removed one is another element, perhaps
// with other components, and the columns of a file must not change their meaning.
//
// The columns of a removed element stay where they are. fill() writes NaN there: a number,
// and 0 above all, would look like a result of an element that is not there.

#include <vector>

#include <Domain.h>

class Element;
class Response;
class Vector;

class LadrunoRecordedElements
{
  public:
    LadrunoRecordedElements() : generation(0) {}

    // forget the list; the recorder is about to ask the elements of theDomain
    void start(const Domain &theDomain);

    // entry i is the element that gave Response i, and the number of columns that the
    // recorder writes for it. An entry that is never set (no element with that tag, or no
    // such response) has no columns, as always.
    void set(int i, const Element *theEle, int numColumns);

    // true if an element was added to or removed from the Domain since the last look
    bool outOfDate(const Domain &theDomain) const {
      return theDomain.ladrunoElementGeneration() != generation;
    }

    // the entries whose element has left the Domain since the last look. Prints one
    // warning for each such element, with the recorder and its tag; `columns` ends the
    // sentence "element 7 was removed; its columns ...".
    const std::vector<int> &newlyRemoved(Domain &theDomain, const char *recorder,
					 int recorderTag, const char *columns);

    // the same, and deletes the Response of each of them and sets its pointer to 0.
    // Returns their number.
    int drop(Domain &theDomain, Response **theResponses, const char *recorder,
	     int recorderTag, const char *columns);

    bool isRemoved(int i) const { return i < (int)entries.size() && entries[i].removed; }
    int numColumns(int i) const { return i < (int)entries.size() ? entries[i].columns : 0; }

    // writes NaN in the columns of entry i, if its element was removed, from row(loc) on;
    // returns the place after them (loc itself if the entry has no columns)
    int fill(int i, Vector &row, int loc) const;

    static double noValue(void);

  private:
    struct Entry {
      int tag;
      unsigned long long serial;   // 0: not set
      int columns;
      bool removed;
    };
    std::vector<Entry> entries;
    std::vector<int> lastRemoved;
    int generation;
};

#endif
