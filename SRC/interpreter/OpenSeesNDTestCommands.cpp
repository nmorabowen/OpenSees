/* *****************************************************************************
Copyright (c) 2015-2017, The Regents of the University of California (Regents).
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

The views and conclusions contained in the software and documentation are those
of the authors and should not be interpreted as representing official policies,
either expressed or implied, of the FreeBSD Project.

REGENTS SPECIFICALLY DISCLAIMS ANY WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE.
THE SOFTWARE AND ACCOMPANYING DOCUMENTATION, IF ANY, PROVIDED HEREUNDER IS
PROVIDED "AS IS". REGENTS HAS NO OBLIGATION TO PROVIDE MAINTENANCE, SUPPORT,
UPDATES, ENHANCEMENTS, OR MODIFICATIONS.

*************************************************************************** */

// ============================================================================
// 2021 By Jose Abell @ Universidad de los Andes, Chile
// www.joseabell.com | https://github.com/jaabell | jaabell@miuandes.cl
// ============================================================================
// Implements simple routines to test nDMaterials using direct strains.
//
// ============================================================================

#include "TimeSeries.h"
#include <LadrunoMaterialStatus.h>   // Ladruno WP-99: LadrunoProbeCommitScope
#include "map"
#include "string.h"
#include "elementAPI.h"
#include "vector"
#include "PathTimeSeries.h"
#include "PathSeries.h"
#include "Vector.h"
#include "Matrix.h"
#include "NDMaterial.h"
#include "Information.h"
#include "Response.h"
#include "MaterialResponse.h"

//Forward declaration for indexing purposes
void * OPS_NDSetStrain();               // To set a trial strain on the material
void * OPS_NDPrintStrain();             // Printing strains to the screen
void * OPS_NDPrintStress();             // Printing strains to the screen
void * OPS_NDGetStrain();               // Return current strains to a list variable
void * OPS_NDGetStress();               // Return current stresses to a list variable
void * OPS_NDGetTangentStiffness();     // Return current tangent stiffness to a list variable
void * OPS_NDCommitState();             // To commit the state of the material after last trial strain
void * OPS_NDUpdateIntegerParameter();  // To change an integer parameter in the material
void * OPS_NDUpdateDoubleParameter();   // To change a double parameter in the material
void * OPS_NDGetResponse();             // To get other responses

void* OPS_NDSetStrain()
{
    int tag = 0;
    double strains[6];

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0)
    {
        opserr << "OPS_NDSetStrain - got incorrect integer tag for material" << endln;
        return 0;
    }


    numdata = 6;
    if (OPS_GetDoubleInput(&numdata, strains) < 0) {
        opserr << "OPS_NDSetStrain - need 6 components of floating-point strains" << endln;
        return 0;
    }

    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDSetStrain - material with tag " << tag << " does not exist" << endln;
        return 0;
    }


    Vector new_strain(6);

    new_strain(0) = strains[0];
    new_strain(1) = strains[1];
    new_strain(2) = strains[2];
    new_strain(3) = strains[3];
    new_strain(4) = strains[4];
    new_strain(5) = strains[5];

    { LadrunoStepScope ladrunoStep(LADRUNO_STEP_OPEN);   // Ladruno WP-260r: a strain step, although no Domain time passes
      mat->setTrialStrain(new_strain); }

    return 0;
}

void* OPS_NDPrintStrain()
{
    int tag = 0;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;

    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDPrintStrain - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    const Vector &strain = mat->getStrain();

    return 0;
}

void* OPS_NDPrintStress()
{
    int tag = 0;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;

    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDPrintStress - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    const Vector &stress = mat->getStress();

    return 0;
}


void* OPS_NDGetStrain()
{
    int tag = 0;
    int size = 6;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;

    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDGetStrain - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    const Vector &strain = mat->getStrain();

    std::vector<double> values(size);
    for (int i = 0; i < 6; i++) {
        values[i] = strain(i);
    }
    if (OPS_SetDoubleOutput(&size, &values[0], false) < 0) {
        opserr << "WARNING OPS_NDGetStress - failed to set double inputs\n";
        return 0;
    }


    return 0;
}



void* OPS_NDGetStress()
{
    int tag = 0;
    int size = 6;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0)
    {
        return 0;
    }


    NDMaterial* mat = OPS_getNDMaterial(tag);
    if (mat == NULL)
    {
        opserr << "OPS_NDGetStress() - Material tag " << tag << " not declared" << endln;
    }

    const Vector &stress = mat->getStress();

    std::vector<double> values(size);
    for (int i = 0; i < 6; i++) {
        values[i] = stress(i);
    }
    if (OPS_SetDoubleOutput(&size, &values[0], false) < 0) {
        opserr << "WARNING OPS_NDGetStress - failed to set double inputs\n";
        return 0;
    }


    return 0;
}

void* OPS_NDGetResponse()
{
    int tag = 0;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0)
    {
        return 0;
    }


    NDMaterial* mat = OPS_getNDMaterial(tag);
    if (mat == NULL)
    {
        opserr << "OPS_NDGetStress() - Material tag " << tag << " not declared" << endln;
    }


    const char* response_type = OPS_GetString();

    Response* theResponse = mat->setResponse(&response_type, 1, opserr);
    theResponse->getResponse();
    Information& theInformation = theResponse->getInformation();

    const Vector &respose = *theInformation.theVector;

    int size = respose.Size();
    std::vector<double> values(size);
    for (int i = 0; i < size; i++) {
        values[i] = respose(i);
    }
    if (OPS_SetDoubleOutput(&size, &values[0], false) < 0) {
        opserr << "WARNING OPS_NDGetStress - failed to set double inputs\n";
        return 0;
    }


    return 0;
}



void* OPS_NDGetTangentStiffness()
{
    int tag = 0;
    int size = 36;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;

    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDGetTangentStiffness - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    const Matrix &stiffness = mat->getTangent();

    std::vector<double> values(size);
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++)
        {
            double one_value = stiffness(i, j);
            values[6 * i + j] = one_value;
        }
    }
    if (OPS_SetDoubleOutput(&size, &values[0], false) < 0) {
        opserr << "WARNING OPS_NDGetStress - failed to set double inputs\n";
        return 0;
    }


    return 0;
}



void* OPS_NDCommitState()
{
    int tag = 0;
    double strains[6];
    int size = 6;
    double stressdata[6] = {1 , 2 , 3, 4, 5, 6};

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;


    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDCommitState - material with tag " << tag << " does not exist" << endln;
        return 0;
    }


    {
        // Ladruno WP-99 hygiene (review #877 minor 4): NDTest commits a material OUTSIDE Domain::commit(), which is the only
        // place the commit-refusal counter is checked and cleared. Scope it like a probe commit so a refusal declared here
        // cannot leak into (and fail) the next real Domain::commit().
        LadrunoProbeCommitScope probe;
        mat->commitState();
    }

    return 0;
}


void* OPS_NDUpdateIntegerParameter()
{

    opserr << "OPS_NDUpdateIntegerParameter" << endln;

    int tag = 0;
    int responseID = 0;
    int theNewIntegerParameterValue = 0;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;
    opserr << "tag = " << tag  << endln;
    if (OPS_GetIntInput(&numdata, &responseID) < 0) return 0;
    opserr << "responseID = " << responseID  << endln;
    if (OPS_GetIntInput(&numdata, &theNewIntegerParameterValue) < 0) return 0;
    opserr << "theNewIntegerParameterValue = " << theNewIntegerParameterValue  << endln;


    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_getNDMaterial - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    Information info;

    info.theInt = theNewIntegerParameterValue;

    mat->updateParameter(responseID, info);

    return 0;
}


void* OPS_NDUpdateDoubleParameter()
{
    int tag = 0;
    int responseID = 0;
    double theNewDoubleParameterValue = 0;

    int numdata = 1;
    if (OPS_GetIntInput(&numdata, &tag) < 0) return 0;
    if (OPS_GetIntInput(&numdata, &responseID) < 0) return 0;
    if (OPS_GetDoubleInput(&numdata, &theNewDoubleParameterValue) < 0) return 0;


    NDMaterial* mat = OPS_getNDMaterial(tag);

    if (mat == NULL)
    {
        opserr << "OPS_NDUpdateDoubleParameter - material with tag " << tag << " does not exist" << endln;
        return 0;
    }

    Information info;

    info.theDouble = theNewDoubleParameterValue;

    mat->updateParameter(responseID, info);

    return 0;
}


namespace {

struct char_cmp {
    bool operator () (const char *a, const char *b) const
    {
        return strcmp(a, b) < 0;
    }
};

typedef std::map<const char *, void *(*)(void), char_cmp> OPS_ParsingFunctionMap;


static OPS_ParsingFunctionMap functionMap;

static int setUpFunctions(void)
{
    functionMap.insert(std::make_pair("SetStrain", &OPS_NDSetStrain));
    functionMap.insert(std::make_pair("CommitState", &OPS_NDCommitState));
    functionMap.insert(std::make_pair("PrintStress", &OPS_NDPrintStress));
    functionMap.insert(std::make_pair("PrintStrain", &OPS_NDPrintStrain));
    functionMap.insert(std::make_pair("GetStrain", &OPS_NDGetStrain));
    functionMap.insert(std::make_pair("GetStress", &OPS_NDGetStress));
    functionMap.insert(std::make_pair("GetTangentStiffness", &OPS_NDGetTangentStiffness));
    functionMap.insert(std::make_pair("UpdateIntegerParameter", &OPS_NDUpdateIntegerParameter));
    functionMap.insert(std::make_pair("UpdateDoubleParameter", &OPS_NDUpdateDoubleParameter));
    functionMap.insert(std::make_pair("GetResponse", &OPS_NDGetResponse));

    return 0;
}
}

int
OPS_NDTest()
{
    static bool initDone = false;
    if (initDone == false) {
        setUpFunctions();
        initDone = true;
    }

    // Identify what specific command of Patch we're calling
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING too few arguments: NDTest cmd? \n";
        opserr << " available commands: SetStrain|CommitState|GetStrain|GetStress \n";
        return -1;
    }

    const char* type = OPS_GetString();

    OPS_ParsingFunctionMap::const_iterator iter = functionMap.find(type);
    if (iter == functionMap.end()) {
        opserr << "WARNING NDTest type " << type << " is unknown\n";
        return -1;
    }

    // Call the function
    (*iter->second)();

    return 0;

}

// ============================================================================
// Ladruno WP-1764 (#1764): SectionTest, one section alone, without element, Domain or analysis.
//
//   new secTag                         -> handle of a copy of that section          (every other verb takes the handle)
//   strain h e1 .. en <-held>          -> code of the section, 0 = accepted. -held: no time passes, as in the update after a revert
//   strain h | force h                 -> n numbers
//   tangent h | initial h              -> n x n numbers, row by row
//   commit h | revert h | start h      -> code of the section (start = revertToStart)
//   rho h                              -> mass of a unit of area
//   response h word ..                 -> numbers of the recorder with these words, or -1 if the section has none
//   copy h                             -> handle of the section's own getCopy()
//   save h <r>                         -> record number: a new record, or beside what record r holds (a copy of the section there)
//   record r                           -> every number of the record, in the order it was written
//   restore r <h>                      -> handle: a new object from the broker, or the live section h
//   parameter h word ..                -> parameter number, or the code of the section if nothing took it
//   update p value                     -> code of Parameter::update
//   shared h g                         -> 4 flags: does the answer in the caller's hand move when another one is asked?
//   stored h                           -> 1 if the section promises that only a call to itself changes its answers (WP-1797)
//   threads h                          -> 1 if the section lets itself be run by several threads
//   threads h copies n e1 .. em        -> forces, tangents and initial tangents of `copies` copies on n threads, over m/order steps
//   clock dt                           -> the time step that the laws see here (1 until it is changed)
//
// A wrong call is a message and an error of the interpreter. A section that says no is not: its code, below zero, is the answer.
// `wipe` frees everything and makes all numbers invalid. ops_Dt and the active element of a model are put back after each verb.
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <tuple>
#include <Channel.h>
#include <DummyStream.h>
#include <FEM_ObjectBrokerAllClasses.h>
#include <ID.h>
#include <LadrunoThreads.h>
#include <OPS_Globals.h>
#include <Parameter.h>
#include <SectionForceDeformation.h>
#include <classTags.h>

namespace {

// A record in memory with the rule of `database File`: an entry is found by kind, shape, dbTag and commitTag, and a second one overwrites it.
class SectionRecord : public Channel
{
public:
    std::vector<double> all;                    // what was written, in order
    int family;                                 // the `new` that the saved section comes from
    int dbTag, classTag;                        // of the section saved first

    SectionRecord() : family(0), dbTag(0), classTag(0) {}

    char *addToProgram() { return 0; }
    int setUpConnection() { return 0; }
    int setNextAddress(const ChannelAddress &) { return 0; }
    ChannelAddress *getLastSendersAddress() { return 0; }
    int isDatastore() { return 1; }
    // One count for the process: sections that were first saved in different records must not meet under one number. It starts far
    // from the numbers of a `database`, which the copies of some laws keep.
    int getDbTag()
    {
        static int lastTag = 1000000;
        return ++lastTag;
    }
    int sendObj(int c, MovableObject &o, ChannelAddress *) { return o.sendSelf(c, *this); }
    int recvObj(int c, MovableObject &o, FEM_ObjectBroker &b, ChannelAddress *) { return o.recvSelf(c, *this, b); }
    int sendMsg(int, int, const Message &, ChannelAddress *) { return -1; }
    int recvMsg(int, int, Message &, ChannelAddress *) { return -1; }

    int sendVector(int d, int c, const Vector &x, ChannelAddress *) { return put('v', x, x.Size(), d, c); }
    int recvVector(int d, int c, Vector &x, ChannelAddress *) { return get('v', x, x.Size(), d, c); }
    int sendID(int d, int c, const ID &x, ChannelAddress *) { return put('i', x, x.Size(), d, c); }
    int recvID(int d, int c, ID &x, ChannelAddress *) { return get('i', x, x.Size(), d, c); }
    int sendMatrix(int d, int c, const Matrix &x, ChannelAddress *)
    {
        Vector row(x.noRows() * x.noCols());
        for (int i = 0; i < row.Size(); i++) row(i) = x(i / x.noCols(), i % x.noCols());
        return put('m', row, x.noRows(), d, c);
    }
    int recvMatrix(int d, int c, Matrix &x, ChannelAddress *)
    {
        Vector row(x.noRows() * x.noCols());
        if (get('m', row, x.noRows(), d, c) < 0) return -1;
        for (int i = 0; i < row.Size(); i++) x(i / x.noCols(), i % x.noCols()) = row(i);
        return 0;
    }

private:
    typedef std::tuple<char, int, int, int, int> Key;       // kind, size, rows, dbTag, commitTag
    std::map<Key, std::vector<double> > entries;

    template <class T> int put(char kind, const T &x, int rows, int d, int c)
    {
        std::vector<double> y(x.Size());
        for (int i = 0; i < x.Size(); i++) y[i] = x(i);
        all.insert(all.end(), y.begin(), y.end());
        entries[Key(kind, x.Size(), rows, d, c)] = y;
        return 0;
    }
    template <class T> int get(char kind, T &x, int rows, int d, int c)
    {
        auto it = entries.find(Key(kind, x.Size(), rows, d, c));
        if (it == entries.end()) return -1;
        for (int i = 0; i < x.Size(); i++) x(i) = it->second[i];     // an ID gets back the int that it gave
        return 0;
    }
};

// The empty constructor of these two never sets the array that recvSelf deletes: a crash. They can also be inside another section, so
// the broker says no. Take this out when they set it, and the rows `new: read` of tests/test_section_contract.py with it.
class SectionBroker : public FEM_ObjectBrokerAllClasses
{
public:
    SectionForceDeformation *getNewSection(int classTag)
    {
        if (classTag == SEC_TAG_LayeredMembraneSection || classTag == SEC_TAG_ReinforcedConcreteLayeredMembraneSection) {
            opserr << "WARNING SectionTest restore: a layered membrane section cannot be read into a new object, only into a live one" << endln;
            return 0;
        }
        return FEM_ObjectBrokerAllClasses::getNewSection(classTag);
    }
};

struct HeldSection { SectionForceDeformation *section; int family; };

std::vector<HeldSection> heldSections;
std::vector<SectionRecord *> heldRecords;
std::vector<Parameter *> heldParameters;
double heldClock = 1.0;

// The section is asked outside a model: a clock of its own (an IMPL-EX law extrapolates with ops_Dt), and no element to ask for a length.
// After `wipe` ops_TheActiveElement still points to the last element of the model that is gone.
struct SectionAlone
{
    double dt;
    Element *element;
    LadrunoStepScope step;
    explicit SectionAlone(bool held = false)
        : dt(ops_Dt), element(ops_TheActiveElement), step(held ? LADRUNO_STEP_HELD : LADRUNO_STEP_OPEN)
    {
        ops_Dt = held ? 0.0 : heldClock;
        ops_TheActiveElement = 0;
    }
    ~SectionAlone() { ops_Dt = dt; ops_TheActiveElement = element; }
};

int sectionTestError(const char *verb, const char *what)
{
    opserr << "WARNING SectionTest " << verb << ": " << what << endln;
    return -1;
}

int keepSection(SectionForceDeformation *s, int family)
{
    HeldSection h = {s, family > 0 ? family : (int)heldSections.size() + 1};
    heldSections.push_back(h);
    return (int)heldSections.size();
}

bool readInt(int &value)
{
    int one = 1;
    return OPS_GetNumRemainingInputArgs() > 0 && OPS_GetIntInput(&one, &value) >= 0;
}

// each verb asks this before it does anything
bool tooManyWords(const char *verb)
{
    if (OPS_GetNumRemainingInputArgs() == 0) return false;
    sectionTestError(verb, "there are words after the end of the call");
    return true;
}

// a number that `new`, `copy`, `save`, `restore` or `parameter` gave out; 0 if it is not one
template <class T> int readHandle(const std::vector<T> &from)
{
    int h = 0;
    return readInt(h) && h >= 1 && h <= (int)from.size() ? h : 0;
}

bool readDoubles(std::vector<double> &x)
{
    int n = (int)x.size();
    return n == 0 || OPS_GetDoubleInput(&n, &x[0]) >= 0;
}

int give(int value)
{
    int one = 1;
    return OPS_SetIntOutput(&one, &value, true);
}

int give(double value)
{
    int one = 1;
    return OPS_SetDoubleOutput(&one, &value, true);
}

int give(std::vector<double> &x)
{
    int n = (int)x.size();
    double none = 0.0;
    return OPS_SetDoubleOutput(&n, n > 0 ? &x[0] : &none, false);
}

bool sameBits(const std::vector<double> &a, const std::vector<double> &b)
{
    return a.size() == b.size() && (a.empty() || memcmp(&a[0], &b[0], a.size() * sizeof(double)) == 0);
}

// an answer that is smaller than the order of its section comes back short or empty, and is not read beyond its end
void append(std::vector<double> &out, const Vector &v, int n)
{
    for (int i = 0; i < n && i < v.Size(); i++) out.push_back(v(i));
}

void append(std::vector<double> &out, const Matrix &m, int n)
{
    for (int i = 0; i < n * n && m.noRows() >= n && m.noCols() >= n; i++) out.push_back(m(i / n, i % n));
}

// A refusal that a law declares at the commit goes to a counter of the process, which Domain::commit() reads. It is taken out again
// here, so that it cannot fail the next commit of a model. The answer is what the section itself says.
int commitAlone(SectionForceDeformation *s)
{
    const int before = ladrunoThreadCommitRefusals();
    const int code = s->commitState();
    ladrunoCommitRefusalCounter() -= ladrunoThreadCommitRefusals() - before;
    return code;
}

int saveIn(SectionRecord &r, SectionForceDeformation *s)
{
    if (s->getDbTag() == 0) s->setDbTag(r.getDbTag());
    return s->sendSelf(0, r);
}

struct ThreadJob
{
    std::vector<SectionForceDeformation *> copies;
    std::vector<double> path, out;
    int order, steps;
};

int numbersPerStep(int order) { return order + 2 * order * order; }

// one copy over the whole path, scaled by 1 to 1/2 so that no two copies do the same
int runCopy(int c, void *ctx)
{
    ThreadJob &job = *(ThreadJob *)ctx;
    SectionForceDeformation *s = job.copies[c];
    const int n = job.order, block = numbersPerStep(n);
    const double scale = 1.0 - 0.5 * c / job.copies.size();
    Vector e(n);
    Element *element = ops_TheActiveElement;                        // one for each thread
    ops_TheActiveElement = 0;
    LadrunoProbeCommitScope probe;                                  // the copies are thrown away: a refusal at their commit is nobody's
    for (int k = 0; k < job.steps; k++) {
        for (int i = 0; i < n; i++) e(i) = scale * job.path[n * k + i];
        s->setTrialSectionDeformation(e);
        double *o = &job.out[(size_t)block * (job.steps * c + k)];
        const Vector &f = s->getStressResultant();
        for (int i = 0; i < n; i++) o[i] = f(i);
        const Matrix &D = s->getSectionTangent();
        for (int i = 0; i < n * n; i++) o[n + i] = D(i / n, i % n);
        const Matrix &K = s->getInitialTangent();
        for (int i = 0; i < n * n; i++) o[n + n * n + i] = K(i / n, i % n);
        s->commitState();
    }
    ops_TheActiveElement = element;
    return 0;
}

int sectionNew()
{
    int tag = 0;
    if (!readInt(tag)) return sectionTestError("new", "want the tag of a section");
    if (tooManyWords("new")) return -1;
    SectionForceDeformation *s = OPS_getSectionForceDeformation(tag);
    if (s == 0) return sectionTestError("new", "there is no section with this tag");
    s = s->getCopy();
    if (s == 0) return sectionTestError("new", "the section gives no copy of itself");
    if (s->getOrder() < 1) {                                        // a Parallel of shells
        delete s;
        return sectionTestError("new", "the section has no strains: its order is 0");
    }
    return give(keepSection(s, 0));
}

int sectionStrain(SectionForceDeformation *s)
{
    const int n = s->getOrder();
    const int given = OPS_GetNumRemainingInputArgs();
    std::vector<double> x;
    if (given == 0) {
        append(x, s->getSectionDeformation(), n);
        return give(x);
    }
    x.resize(n);
    if (given < n || given > n + 1 || !readDoubles(x)) return sectionTestError("strain", "want as many strains as the order of the section, and <-held>");
    bool held = false;
    if (given == n + 1) {
        const char *word = OPS_GetString();
        held = word != 0 && strcmp(word, "-held") == 0;
        if (!held) return sectionTestError("strain", "the only word after the strains is -held");
    }
    Vector e(n);
    for (int i = 0; i < n; i++) e(i) = x[i];
    SectionAlone alone(held);
    return give(s->setTrialSectionDeformation(e));
}

int sectionSave(const HeldSection &h)
{
    int r = 0;
    if (OPS_GetNumRemainingInputArgs() > 0 && (r = readHandle(heldRecords)) == 0) return sectionTestError("save", "there is no such record");
    if (tooManyWords("save")) return -1;
    if (r > 0 && heldRecords[r - 1]->family != h.family) return sectionTestError("save", "the section does not come from the same `new` as the one in the record");
    SectionAlone alone;
    if (r > 0) {
        const int code = saveIn(*heldRecords[r - 1], h.section);
        return give(code < 0 ? code : r);
    }
    SectionRecord *record = new SectionRecord;
    heldRecords.push_back(record);
    const int code = saveIn(*record, h.section);
    record->family = h.family;
    record->dbTag = h.section->getDbTag();
    record->classTag = h.section->getClassTag();
    return give(code < 0 ? code : (int)heldRecords.size());
}

int sectionRestore()
{
    static SectionBroker broker;
    const int r = readHandle(heldRecords);
    if (r == 0) return sectionTestError("restore", "there is no such record");
    SectionRecord &record = *heldRecords[r - 1];
    int h = 0;
    if (OPS_GetNumRemainingInputArgs() > 0) {
        if ((h = readHandle(heldSections)) == 0) return sectionTestError("restore", "there is no section with this handle");
        // another layout would write outside the arrays of some sections (#1750)
        if (heldSections[h - 1].family != record.family) return sectionTestError("restore", "the live section does not come from the same `new` as the saved one");
    }
    if (tooManyWords("restore")) return -1;
    SectionAlone alone;
    SectionForceDeformation *s = h > 0 ? heldSections[h - 1].section : broker.getNewSection(record.classTag);
    if (s == 0) { opserr << "WARNING SectionTest restore: the broker gives no section of this class" << endln; return give(-1); }
    s->setDbTag(record.dbTag);
    const int code = s->recvSelf(0, record, broker);
    if (h > 0) return give(code < 0 ? code : h);
    if (code < 0 || s->getOrder() < 1) {                            // half read: nobody gets a handle of it
        delete s;
        return give(code < 0 ? code : -1);
    }
    return give(keepSection(s, record.family));
}

// what is left of the call, as words: the number of a layer comes as an int
bool readWords(const char *verb, std::vector<std::string> &words, std::vector<const char *> &argv)
{
    while (OPS_GetNumRemainingInputArgs() > 0) {
        char buffer[129] = {0};                                     // a word of 128 letters comes without its end
        const char *word = OPS_GetStringFromAll(buffer, 128);
        if (word != buffer) { sectionTestError(verb, "the words are names and numbers"); return false; }
        if (strlen(word) > 127) { sectionTestError(verb, "a word has 127 letters at most"); return false; }
        words.push_back(word);
    }
    if (words.empty()) { sectionTestError(verb, "want the words of what is asked"); return false; }
    for (size_t i = 0; i < words.size(); i++) argv.push_back(words[i].c_str());
    return true;
}

int sectionResponse(SectionForceDeformation *s)
{
    std::vector<std::string> words;
    std::vector<const char *> argv;
    if (!readWords("response", words, argv)) return -1;
    SectionAlone alone;
    DummyStream nowhere;
    Response *response = s->setResponse(&argv[0], (int)argv.size(), nowhere);
    if (response == 0) return give(-1);
    const int code = response->getResponse();
    Information &info = response->getInformation();
    std::vector<double> x;
    if (code >= 0 && info.theType != UnknownType && (info.theType != VectorType || info.theVector != 0)) {
        const Vector &data = info.getData();
        append(x, data, data.Size());
    }
    delete response;
    return code < 0 ? give(code) : give(x);
}

int sectionParameter(SectionForceDeformation *s)
{
    std::vector<std::string> words;
    std::vector<const char *> argv;
    if (!readWords("parameter", words, argv)) return -1;
    SectionAlone alone;
    Parameter *p = new Parameter((int)heldParameters.size() + 1, 0, 0, 0);
    heldParameters.push_back(p);
    const int code = s->setParameter(&argv[0], (int)argv.size(), *p);
    if (code < 0) {                                                 // nothing took it: there is nothing to update
        delete p;
        heldParameters.pop_back();
        return give(code);
    }
    return give((int)heldParameters.size());
}

// 1 own tangent, by the own initial one; 2 tangent, 3 force, 4 initial tangent, by another section
int sectionShared(SectionForceDeformation *a, SectionForceDeformation *b)
{
    const int n = a->getOrder();
    SectionAlone alone;
    std::vector<double> flags;
    for (int k = 0; k < 4; k++) {
        std::vector<double> before, after;
        if (k == 2) {
            const Vector &mine = a->getStressResultant();
            append(before, mine, n);
            b->getStressResultant();
            append(after, mine, n);
        } else {
            const Matrix &mine = k == 3 ? a->getInitialTangent() : a->getSectionTangent();
            append(before, mine, n);
            if (k == 1) b->getSectionTangent();
            else (k == 0 ? a : b)->getInitialTangent();
            append(after, mine, n);
        }
        flags.push_back(sameBits(before, after) ? 0.0 : 1.0);
    }
    return give(flags);
}

int sectionThreads(SectionForceDeformation *s)
{
    if (OPS_GetNumRemainingInputArgs() == 0) return give(s->ladrunoThreadSafeUpdate() && s->ladrunoThreadSafeForm() ? 1 : 0);
    int copies = 0, n = 0;
    if (!readInt(copies) || !readInt(n) || copies < 1 || copies > 4096 || n < 1 || n > 256) return sectionTestError("threads", "want how many copies, up to 4096, and how many threads, up to 256");
    ThreadJob job;
    job.order = s->getOrder();
    const int given = OPS_GetNumRemainingInputArgs();
    if (given == 0 || given % job.order != 0) return sectionTestError("threads", "want the strains of whole steps");
    job.steps = given / job.order;
    if ((double)copies * job.steps * numbersPerStep(job.order) > 1e7) return sectionTestError("threads", "the answer would have more than 1e7 numbers");
    job.path.resize(given);
    if (!readDoubles(job.path)) return sectionTestError("threads", "the strains are numbers");
    if (n > 1 && !(s->ladrunoThreadSafeUpdate() && s->ladrunoThreadSafeForm())) return sectionTestError("threads", "this section asks for one thread");
    for (int c = 0; c < copies; c++) {
        SectionForceDeformation *one = s->getCopy();
        if (one == 0) {
            for (size_t i = 0; i < job.copies.size(); i++) delete job.copies[i];
            return sectionTestError("threads", "the section gives no copy of itself");
        }
        job.copies.push_back(one);
    }
    job.out.resize((size_t)numbersPerStep(job.order) * job.steps * copies);
    {
        SectionAlone alone;
        ladruno_parallelFor(copies, n, 1, runCopy, &job, 0);        // marks the threads, or Matrix::Solve gives all of them one work array
    }
    for (int c = 0; c < copies; c++) delete job.copies[c];
    return give(job.out);
}

// the verbs that take one section and nothing else
int sectionAsk(const std::string &verb, const HeldSection &h)
{
    SectionForceDeformation *s = h.section;
    const int n = s->getOrder();
    std::vector<double> x;
    SectionAlone alone(verb == "revert" || verb == "start");
    if (verb == "force") append(x, s->getStressResultant(), n);
    else if (verb == "tangent") append(x, s->getSectionTangent(), n);
    else if (verb == "initial") append(x, s->getInitialTangent(), n);
    else if (verb == "rho") return give(s->getRho());
    else if (verb == "stored") return give(s->ladrunoResponseStored() ? 1 : 0);
    else if (verb == "commit") return give(commitAlone(s));
    else if (verb == "revert") return give(s->revertToLastCommit());
    else if (verb == "start") return give(s->revertToStart());
    else {                                                          // copy
        SectionForceDeformation *c = s->getCopy();
        return c == 0 ? sectionTestError("copy", "the section gives no copy of itself") : give(keepSection(c, h.family));
    }
    return give(x);
}

}   // namespace

void OPS_clearAllSectionTest()
{
    for (size_t i = 0; i < heldParameters.size(); i++) delete heldParameters[i];
    for (size_t i = 0; i < heldSections.size(); i++) delete heldSections[i].section;
    for (size_t i = 0; i < heldRecords.size(); i++) delete heldRecords[i];
    heldParameters.clear();
    heldSections.clear();
    heldRecords.clear();
    heldClock = 1.0;
}

int OPS_SectionTest()
{
    const char *want = "want new|strain|force|tangent|initial|commit|revert|start|rho|response|copy|save|record|restore|parameter|update|shared|stored|threads|clock";
    if (OPS_GetNumRemainingInputArgs() < 1) return sectionTestError("", want);
    const char *word = OPS_GetString();
    const std::string verb = word != 0 ? word : "";

    if (verb == "new") return sectionNew();
    if (verb == "restore") return sectionRestore();
    if (verb == "clock") {
        std::vector<double> dt(1);
        if (!readDoubles(dt) || !(dt[0] >= 0.0) || !std::isfinite(dt[0])) return sectionTestError("clock", "want a time step that is not negative");
        if (tooManyWords("clock")) return -1;
        heldClock = dt[0];
        return 0;
    }
    if (verb == "record") {
        const int r = readHandle(heldRecords);
        if (r == 0) return sectionTestError("record", "there is no such record");
        return tooManyWords("record") ? -1 : give(heldRecords[r - 1]->all);
    }
    if (verb == "update") {
        const int p = readHandle(heldParameters);
        std::vector<double> value(1);
        if (p == 0 || !readDoubles(value)) return sectionTestError("update", "want the number of a parameter and its value");
        if (tooManyWords("update")) return -1;
        SectionAlone alone;
        return give(heldParameters[p - 1]->update(value[0]));
    }

    const bool plain = verb == "force" || verb == "tangent" || verb == "initial" || verb == "commit" || verb == "revert" || verb == "start" || verb == "rho" || verb == "stored" || verb == "copy";
    if (!plain && verb != "strain" && verb != "save" && verb != "response" && verb != "parameter" && verb != "shared" && verb != "threads") return sectionTestError(verb.c_str(), want);
    const int h = readHandle(heldSections);
    if (h == 0) return sectionTestError(verb.c_str(), "there is no section with this handle");
    const HeldSection held = heldSections[h - 1];
    if (verb == "strain") return sectionStrain(held.section);
    if (verb == "save") return sectionSave(held);
    if (verb == "response") return sectionResponse(held.section);
    if (verb == "parameter") return sectionParameter(held.section);
    if (verb == "threads") return sectionThreads(held.section);
    if (verb == "shared") {
        const int g = readHandle(heldSections);
        if (g == 0 || heldSections[g - 1].section->getOrder() != held.section->getOrder()) return sectionTestError("shared", "want two sections of one order");
        if (tooManyWords("shared")) return -1;
        return sectionShared(held.section, heldSections[g - 1].section);
    }
    if (tooManyWords(verb.c_str())) return -1;
    return sectionAsk(verb, held);
}
