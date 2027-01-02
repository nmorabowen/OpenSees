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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 01/2027
//
// LadrunoLimitIO -- see the header. The reader takes the file in the order of read_problem in
// tests/limit_problem_file.py, so that a file with two faults gets the same code from both.

#include "LadrunoLimitIO.h"

#include <algorithm>
#include <cstdio>
#include <new>
#include <set>
#include <stdexcept>

#ifdef _WIN32
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#else
#  include <fcntl.h>
#  include <sys/stat.h>
#  include <unistd.h>
#endif

#ifdef _HDF5
#  include <hdf5.h>
#endif

namespace ladruno_limit {

// --- files on disk: HDF5 takes UTF-8 names on Windows too, so the rest of this file does as well ---------------------

namespace {

#ifdef _WIN32
std::wstring wide(const std::string &s)
{
  const int n = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, NULL, 0);
  std::wstring out((std::size_t)(n > 0 ? n : 1), L'\0');
  if (n > 0) MultiByteToWideChar(CP_UTF8, 0, s.c_str(), -1, &out[0], n);
  out.resize(out.size() - 1);
  return out;
}

bool exists(const std::string &path) { return GetFileAttributesW(wide(path).c_str()) != INVALID_FILE_ATTRIBUTES; }

// Creates an empty file under a free name. False when the name is taken or the file cannot be created.
bool createNew(const std::string &path)
{
  const HANDLE file = CreateFileW(wide(path).c_str(), GENERIC_WRITE, 0, NULL, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, NULL);
  if (file == INVALID_HANDLE_VALUE) return false;
  CloseHandle(file);
  return true;
}

// Renames only onto a free name.
bool renameToFree(const std::string &from, const std::string &to)
{
  return MoveFileExW(wide(from).c_str(), wide(to).c_str(), 0) != 0;
}
#else
// True also for a file that cannot be read and for a link to nothing.
bool exists(const std::string &path)
{
  struct stat s;
  return lstat(path.c_str(), &s) == 0;
}

// Creates an empty file under a free name. False when the name is taken or the file cannot be created.
bool createNew(const std::string &path)
{
  const int file = open(path.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
  if (file < 0) return false;
  close(file);
  return true;
}

// Renames only onto a free name. A file system without hard links leaves a moment between the look and the rename.
bool renameToFree(const std::string &from, const std::string &to)
{
  if (link(from.c_str(), to.c_str()) == 0) {
    unlink(from.c_str());
    return true;
  }
  return !exists(to) && std::rename(from.c_str(), to.c_str()) == 0;
}
#endif

}  // namespace

bool removeFile(const std::string &path)
{
#ifdef _WIN32
  return _wremove(wide(path).c_str()) == 0;
#else
  return std::remove(path.c_str()) == 0;
#endif
}

#ifndef _HDF5

bool hdf5Available() { return false; }

void readProblem(const std::string &, Problem &)
{
  throw Refusal("no_hdf5", "this build has no HDF5 library (1.12 or later), which the .la.h5 problem file needs");
}

void writeProgram(const std::string &, const ConicProgram &)
{
  throw Refusal("no_hdf5", "this build has no HDF5 library (1.12 or later), which the .program.h5 file needs");
}

Occupant occupantOf(const std::string &path) { return exists(path) ? Occupant::Other : Occupant::Nothing; }

#else

bool hdf5Available() { return true; }

namespace {

const char *const PROBLEM_FORMAT = "ladruno-limit-problem-h5";
const char *const PROGRAM_FORMAT = "ladruno-limit-program-h5";
const int FILE_VERSION = 1;
const int RECORD_VERSION = 0;
const hsize_t MAX_PROVENANCE_TEXTS = 256;
const std::size_t MAX_PROVENANCE_BYTES = 1048576;

// Silences the HDF5 error stack: a missing name is a refusal here, not a library error.
class Quiet
{
public:
  Quiet() { H5Eget_auto2(H5E_DEFAULT, &function, &data); H5Eset_auto2(H5E_DEFAULT, NULL, NULL); }
  ~Quiet() { H5Eset_auto2(H5E_DEFAULT, function, data); }

private:
  H5E_auto2_t function;
  void *data;
};

// An HDF5 identifier with its closing function.
class Handle
{
public:
  Handle(hid_t theId, herr_t (*theClose)(hid_t)) : id(theId), close(theClose) {}
  Handle(Handle &&o) : id(o.id), close(o.close) { o.id = -1; }
  ~Handle() { if (id >= 0) close(id); }
  operator hid_t() const { return id; }
  // Closes now and says whether that worked: a write error can appear as late as here.
  bool closeNow() { const hid_t i = id; id = -1; return i >= 0 && close(i) >= 0; }

private:
  Handle(const Handle &);
  Handle &operator=(const Handle &);
  hid_t id;
  herr_t (*close)(hid_t);
};

// A group with its absolute path, for the messages.
struct Group {
  Handle id;
  std::string path;
  std::string item(const std::string &name) const { return (path == "/" ? "" : path) + "/" + name; }
  std::string attribute(const std::string &name) const { return path + "@" + name; }
};

typedef std::set<std::string> Names;

bool validUtf8(const std::string &s)
{
  for (std::size_t i = 0; i < s.size();) {
    const unsigned char c = (unsigned char)s[i];
    const int more = c < 0x80 ? 0 : c >= 0xc2 && c < 0xe0 ? 1 : c >= 0xe0 && c < 0xf0 ? 2 : c >= 0xf0 && c < 0xf5 ? 3 : -1;
    if (more < 0 || (more > 0 && i + more >= s.size())) return false;
    for (int k = 1; k <= more; k++)
      if (((unsigned char)s[i + k] & 0xc0) != 0x80) return false;
    const unsigned char d = more > 0 ? (unsigned char)s[i + 1] : 0;
    if ((c == 0xe0 && d < 0xa0) || (c == 0xed && d >= 0xa0) || (c == 0xf0 && d < 0x90) || (c == 0xf4 && d >= 0x90)) return false;
    i += more + 1;
  }
  return true;
}

herr_t addName(hid_t, const char *name, const H5L_info2_t *, void *names)
{
  try {
    static_cast<std::vector<std::string> *>(names)->push_back(name);
    return 0;
  } catch (const std::bad_alloc &) {   // no exception may cross the C library
    return -1;
  }
}

// The names of a group's links, sorted. One pass: asked for by index, HDF5 sorts all the links again for every name.
std::vector<std::string> linkNames(const Group &group)
{
  std::vector<std::string> names;
  if (H5Literate2(group.id, H5_INDEX_NAME, H5_ITER_NATIVE, NULL, addName, &names) < 0)
    throw std::runtime_error("the names in " + group.path + " cannot be read");
  std::sort(names.begin(), names.end());
  return names;
}

herr_t addAttributeName(hid_t group, const char *name, const H5A_info_t *, void *names) { return addName(group, name, NULL, names); }

// The names of a group's attributes, sorted, in one pass for the same reason.
std::vector<std::string> attributeNames(const Group &group)
{
  std::vector<std::string> names;
  if (H5Aiterate2(group.id, H5_INDEX_NAME, H5_ITER_NATIVE, NULL, addAttributeName, &names) < 0)
    throw std::runtime_error("the attributes of " + group.path + " cannot be read");
  std::sort(names.begin(), names.end());
  return names;
}

hsize_t numAttributes(hid_t object)
{
  H5O_info2_t info;
  return H5Oget_info3(object, &info, H5O_INFO_NUM_ATTRS) >= 0 ? info.num_attrs : 0;
}

// Refuses every attribute and item the layout does not list.
void onlyNames(const Group &group, const Names &attributes, const Names &items)
{
  const hsize_t n = numAttributes(group.id);
  for (hsize_t i = 0; i < n; i++) {
    Handle a(H5Aopen_by_idx(group.id, ".", H5_INDEX_NAME, H5_ITER_INC, i, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    const ssize_t length = H5Aget_name(a, 0, NULL);
    std::vector<char> name((std::size_t)(length > 0 ? length : 0) + 1, '\0');
    H5Aget_name(a, name.size(), name.data());
    require(attributes.count(name.data()) > 0, "h5_unknown", group.attribute(name.data()));
  }
  for (const std::string &name : linkNames(group)) require(items.count(name) > 0, "h5_unknown", group.item(name));
}

bool hasAttribute(const Group &group, const char *name) { return H5Aexists(group.id, name) > 0; }

// The number of values of an attribute's or a dataset's space; the shape goes to `dims`. False for a null space.
bool extent(hid_t space, std::vector<hsize_t> &dims)
{
  dims.clear();
  if (H5Sget_simple_extent_type(space) == H5S_NULL) return false;
  const int rank = H5Sget_simple_extent_ndims(space);
  dims.resize((std::size_t)(rank > 0 ? rank : 0));
  if (rank > 0) H5Sget_simple_extent_dims(space, dims.data(), NULL);
  return true;
}

Handle openAttribute(const Group &group, const char *name, std::vector<hsize_t> &dims)
{
  require(hasAttribute(group, name), "h5_missing", group.attribute(name));
  Handle a(H5Aopen(group.id, name, H5P_DEFAULT), H5Aclose);
  Handle space(H5Aget_space(a), H5Sclose);
  require(extent(space, dims), "h5_shape", group.attribute(name));
  return a;
}

// A string attribute: a scalar or an array of length 1, of fixed or variable length.
std::string text(const Group &group, const char *name, bool optional = false)
{
  if (optional && !hasAttribute(group, name)) return std::string();
  std::vector<hsize_t> dims;
  Handle a = openAttribute(group, name, dims);
  require(dims.empty() || (dims.size() == 1 && dims[0] == 1), "h5_shape", group.attribute(name));
  Handle type(H5Aget_type(a), H5Tclose);
  require(H5Tget_class(type) == H5T_STRING, "h5_dtype", group.attribute(name));
  std::string value;
  bool ok;
  if (H5Tis_variable_str(type) > 0) {
    char *p = NULL;
    ok = H5Aread(a, type, &p) >= 0;
    if (ok && p) value = p;
    if (p) H5free_memory(p);
  } else {
    std::vector<char> bytes(H5Tget_size(type), '\0');
    ok = H5Aread(a, type, bytes.data()) >= 0;
    const H5T_str_t padding = H5Tget_strpad(type);
    value.assign(bytes.data(), bytes.size());
    if (padding == H5T_STR_NULLTERM) value = value.substr(0, value.find('\0'));
    if (padding == H5T_STR_SPACEPAD) value.erase(value.find_last_not_of(' ') + 1);
    value.erase(value.find_last_not_of('\0') + 1);   // padding, and with blanks the zeros before them, as h5py reads it
  }
  require(ok && validUtf8(value), "h5_dtype", group.attribute(name));
  if (LADRUNO_MUTATE_LIMIT != MUT_ZEROTEXT)   // both interpreters would cut the text there
    require(value.find('\0') == std::string::npos, "h5_dtype", group.attribute(name) + ": a zero byte inside the text");
  return value;
}

// A numeric attribute of exactly the file type `type`: `count` values, or for count 0 a scalar or an array of length 1.
template <class T>
void numbers(const Group &group, const char *name, hid_t type, hid_t memory, std::size_t count, T *out)
{
  std::vector<hsize_t> dims;
  Handle a = openAttribute(group, name, dims);
  Handle found(H5Aget_type(a), H5Tclose);
  require(H5Tequal(found, type) > 0, "h5_dtype", group.attribute(name));
  const bool shaped = count == 0 ? dims.empty() || (dims.size() == 1 && dims[0] == 1) : dims.size() == 1 && dims[0] == count;
  require(shaped, "h5_shape", group.attribute(name));
  require(H5Aread(a, memory, out) >= 0, "h5_dtype", group.attribute(name) + " cannot be read");
}

i64 int32Attribute(const Group &group, const char *name)
{
  int value = 0;
  numbers(group, name, H5T_STD_I32LE, H5T_NATIVE_INT, 0, &value);
  return value;
}

double realAttribute(const Group &group, const char *name)
{
  double value = 0.0;
  numbers(group, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 0, &value);
  return value;
}

void vectorAttribute(const Group &group, const char *name, double out[3])
{
  numbers(group, name, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 3, out);
}

// True when the group has an object of this kind under the name.
bool hasItem(const Group &group, const std::string &name, H5O_type_t type)
{
  if (H5Lexists(group.id, name.c_str(), H5P_DEFAULT) <= 0) return false;
  H5O_info2_t info;
  return H5Oget_info_by_name3(group.id, name.c_str(), &info, H5O_INFO_BASIC, H5P_DEFAULT) >= 0 && info.type == type;
}

bool hasLink(const Group &group, const std::string &name) { return H5Lexists(group.id, name.c_str(), H5P_DEFAULT) > 0; }

hid_t fileType(const double *) { return H5T_IEEE_F64LE; }
hid_t fileType(const i64 *) { return H5T_STD_I64LE; }
hid_t memoryType(const double *) { return H5T_NATIVE_DOUBLE; }
hid_t memoryType(const i64 *) { return H5T_NATIVE_INT64; }

// A dataset whose type, shape and storage are accepted and whose values are not read yet. The rows of arrays that belong
// together are compared before memory is taken for them.
template <class T> struct Dataset {
  Handle id;
  std::string path;
  std::vector<hsize_t> dims;

  hsize_t rows() const { return dims[0]; }
  void read(std::vector<T> &out) const
  {
    const T *tag = NULL;
    std::size_t n = 1;
    for (hsize_t d : dims) n *= (std::size_t)d;   // cannot wrap: storedHere() compared it with the bytes in the file
    out.resize(n);
    if (H5Dread(id, memoryType(tag), H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()) < 0)
      throw std::runtime_error(path + " cannot be read");
  }
};

// Every value has its bytes in the file (237f_limit_files.md 1). H5Dget_space_status does not say so: it calls virtual and
// external datasets allocated, and chunks too, which H5Dwrite_chunk can write with fewer bytes than H5Dread then copies. The
// product of the shape must be exact: HDF5 stores 16 bytes for (2^64/3 + 1, 3) doubles and calls them complete.
bool storedHere(hid_t data, const std::vector<hsize_t> &dims, std::size_t valueBytes)
{
  Handle layout(H5Dget_create_plist(data), H5Pclose);
  const H5D_layout_t kind = layout >= 0 ? H5Pget_layout(layout) : H5D_LAYOUT_ERROR;
  if (LADRUNO_MUTATE_LIMIT == MUT_LAXSTORAGE && kind == H5D_CHUNKED && H5Pget_nfilters(layout) > 0) return true;
  hsize_t bytes = valueBytes;
  for (hsize_t d : dims) {
    if (d > (hsize_t)-1 / bytes) return false;
    bytes *= d;
  }
  return (kind == H5D_CONTIGUOUS || kind == H5D_COMPACT) && H5Pget_external_count(layout) == 0 && H5Dget_storage_size(data) == bytes;
}

// Opens a dataset of shape (rows,) + trailing and exactly the type of T. rows < 0 takes any number; no dataset is empty.
template <class T>
Dataset<T> openDataset(const Group &group, const char *name, const std::vector<hsize_t> &trailing, i64 rows = -1)
{
  const std::string path = group.item(name);
  const T *tag = NULL;
  require(hasItem(group, name, H5O_TYPE_DATASET), "h5_missing", path);
  Handle data(H5Dopen2(group.id, name, H5P_DEFAULT), H5Dclose);
  require(numAttributes(data) == 0, "h5_unknown", "an attribute of " + path);
  Handle type(H5Dget_type(data), H5Tclose);
  require(H5Tequal(type, fileType(tag)) > 0, "h5_dtype", path);
  Handle space(H5Dget_space(data), H5Sclose);
  std::vector<hsize_t> dims;
  const bool simple = extent(space, dims);
  require(simple && dims.size() == 1 + trailing.size() && std::equal(trailing.begin(), trailing.end(), dims.begin() + 1),
          "h5_shape", path);
  require(rows < 0 || dims[0] == (hsize_t)rows, "h5_shape", path);
  require(dims[0] > 0, "h5_shape", path + ": a dataset without rows is left out");
  require(storedHere(data, dims, sizeof(T)), "h5_storage", path + " is not a contiguous or compact dataset with all its bytes in the file");
  return Dataset<T>{std::move(data), path, dims};
}

Group child(const Group &parent, const std::string &name)
{
  require(hasItem(parent, name, H5O_TYPE_GROUP), "h5_missing", parent.item(name));
  return Group{Handle(H5Gopen2(parent.id, name.c_str(), H5P_DEFAULT), H5Gclose), parent.item(name)};
}

// The children of an indexed group in numeric order; an absent group has none.
std::vector<Group> children(const Group &root, const char *name)
{
  std::vector<Group> list;
  if (!hasLink(root, name)) return list;
  const Group group = child(root, name);
  const std::vector<std::string> names = linkNames(group);
  onlyNames(group, Names(), Names(names.begin(), names.end()));
  const Names found(names.begin(), names.end());
  require(!names.empty(), "h5_index", group.path);
  for (std::size_t i = 0; i < names.size(); i++) require(found.count(std::to_string(i)) > 0, "h5_index", group.path);
  for (std::size_t i = 0; i < names.size(); i++) list.push_back(child(group, std::to_string(i)));
  return list;
}

void sixTable(const Group &group, const char *name, std::size_t rows, std::vector<Six> &out)
{
  out.assign(rows, Six());
  if (rows == 0) return;
  std::vector<double> values;
  openDataset<double>(group, name, {6}, (i64)rows).read(values);
  for (std::size_t i = 0; i < rows; i++) std::copy(values.begin() + 6 * i, values.begin() + 6 * (i + 1), out[i].begin());
}

Query readQuery(const Group &group, std::size_t nF)
{
  Query query;
  query.form = text(group, "FORM");
  const bool ray = query.form == "ray", fixed = query.form == "fixed_components";
  require(ray || fixed || query.form == "support", "query_form", "'" + query.form + "'");
  Names items = {"RESTRAINED"};
  if (nF > 0) {
    if (ray) items.insert({"F0", "F1"});
    else items.insert("DIRECTION");
  }
  if (fixed) items.insert({"FIXED_COMPONENTS", "FIXED_VALUES"});
  onlyNames(group, {"ID", "FORM"}, items);
  query.id = text(group, "ID");
  std::vector<i64> pairs;
  if (hasLink(group, "RESTRAINED")) {
    openDataset<i64>(group, "RESTRAINED", {2}).read(pairs);
    for (std::size_t i = 0; i < pairs.size(); i += 2) query.restrained.push_back({pairs[i], pairs[i + 1]});
  }
  if (ray) {
    sixTable(group, "F0", nF, query.F0);
    sixTable(group, "F1", nF, query.F1);
  } else {
    sixTable(group, "DIRECTION", nF, query.direction);
  }
  if (fixed && (hasLink(group, "FIXED_COMPONENTS") || hasLink(group, "FIXED_VALUES"))) {
    std::vector<double> values;
    const Dataset<i64> components = openDataset<i64>(group, "FIXED_COMPONENTS", {2});
    openDataset<double>(group, "FIXED_VALUES", {}, (i64)components.rows()).read(values);
    components.read(pairs);
    for (std::size_t i = 0; i < values.size(); i++) query.fixed.push_back({pairs[2 * i], pairs[2 * i + 1], values[i]});
  }
  return query;
}

// A letter a-z and then at most 63 of a-z, 0-9 and _.
bool provenanceName(const std::string &name)
{
  if (name.empty() || name.size() > 64 || name[0] < 'a' || name[0] > 'z') return false;
  for (char c : name)
    if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_')) return false;
  return true;
}

// The optional group of texts on where the problem came from (237f_limit_files.md 2.9). They are checked as texts and then
// forgotten: the hash does not cover them, and nothing in the engine may depend on them.
void checkProvenance(const Group &root)
{
  if (!hasLink(root, "PROVENANCE")) return;
  const Group group = child(root, "PROVENANCE");
  require(numAttributes(group.id) <= MAX_PROVENANCE_TEXTS, "h5_shape", group.path + ": more than 256 attributes");
  const std::vector<std::string> names = attributeNames(group);
  for (const std::string &name : names) require(provenanceName(name), "h5_unknown", group.attribute(name));
  for (const std::string &name : linkNames(group)) throw Refusal("h5_unknown", group.item(name));
  for (const std::string &name : names)
    require(text(group, name.c_str()).size() <= MAX_PROVENANCE_BYTES, "h5_shape", group.attribute(name) + ": more than 1048576 bytes");
}

void readDocument(const Group &root, Problem &P)
{
  const std::string format = text(root, "FORMAT");
  require(format == PROBLEM_FORMAT, "h5_format", "'" + format + "'");
  require(int32Attribute(root, "FORMAT_VERSION") == FILE_VERSION, "h5_version");
  P.recordVersion = int32Attribute(root, "RECORD_VERSION");
  require(P.recordVersion == RECORD_VERSION, "format_version");
  onlyNames(root, {"FORMAT", "FORMAT_VERSION", "RECORD_VERSION", "NAME", "RECORD_ARRAYS", "UNITS_LENGTH", "UNITS_FORCE",
                   "LENGTH_SCALE", "PROBLEM_SHA256"},
            {"CONVENTIONS", "DOMAIN", "MESH", "LOADS", "REGIONS", "BOUNDARY_SETS", "FOOTINGS", "QUERIES", "PROVENANCE"});

  {
    const Group mesh = child(root, "MESH");
    onlyNames(mesh, {}, {"NODES", "TETS", "ELEMENT_REGION", "FACETS", "FACET_SET"});
    const Dataset<double> nodes = openDataset<double>(mesh, "NODES", {3});
    const Dataset<i64> tets = openDataset<i64>(mesh, "TETS", {10});
    const Dataset<i64> elementRegion = openDataset<i64>(mesh, "ELEMENT_REGION", {});
    const Dataset<i64> facets = openDataset<i64>(mesh, "FACETS", {2});
    const Dataset<i64> facetSet = openDataset<i64>(mesh, "FACET_SET", {});
    const Group tractions = child(root, "LOADS");
    onlyNames(tractions, {}, {"T0", "T1"});
    const Dataset<double> t0 = openDataset<double>(tractions, "T0", {3, 3}), t1 = openDataset<double>(tractions, "T1", {3, 3});
    require(elementRegion.rows() == tets.rows(), "h5_shape", elementRegion.path);
    require(facetSet.rows() == facets.rows(), "h5_shape", facetSet.path);
    require(t0.rows() == facets.rows(), "h5_shape", t0.path);
    require(t1.rows() == facets.rows(), "h5_shape", t1.path);
    nodes.read(P.nodes);
    tets.read(P.tets);
    elementRegion.read(P.elementRegion);
    facets.read(P.facets);
    facetSet.read(P.facetSet);
    t0.read(P.t0);
    t1.read(P.t1);
  }

  {
    static const char *const CONVENTIONS[][2] = {
        {"SIGN", "tension_positive"}, {"STRESS_SHEAR", "tensor"}, {"STRAIN_RATE_SHEAR", "engineering"}, {"TET10", "vtk"},
        {"FACETS", "opposite_vertex_outward"}, {"FOOTING_RESULTANT", "footing_on_soil"}, {"VOIGT", "xx,yy,zz,xy,yz,zx"}};
    const Group group = child(root, "CONVENTIONS");
    Names names;
    for (const auto &row : CONVENTIONS) names.insert(row[0]);
    onlyNames(group, names, {});
    bool equal = true;
    for (const auto &row : CONVENTIONS) equal = (text(group, row[0]) == row[1]) && equal;   // reads every one
    require(equal, "conventions");
  }

  for (const Group &group : children(root, "REGIONS")) {
    onlyNames(group, {"NAME", "CRITERION", "K", "ALPHA", "B0", "B1"}, {});
    Region region;
    region.name = text(group, "NAME", true);
    region.criterion = text(group, "CRITERION");
    region.k = realAttribute(group, "K");
    region.hasAlpha = hasAttribute(group, "ALPHA");
    if (region.hasAlpha) region.alpha = realAttribute(group, "ALPHA");
    vectorAttribute(group, "B0", region.b0);
    vectorAttribute(group, "B1", region.b1);
    P.regions.push_back(region);
  }
  for (const Group &group : children(root, "FOOTINGS")) {
    onlyNames(group, {"NAME", "X_REF", "INTERFACE_LAW"}, {});
    Footing footing;
    footing.name = text(group, "NAME", true);
    vectorAttribute(group, "X_REF", footing.xRef);
    footing.interfaceLaw = text(group, "INTERFACE_LAW");
    P.footings.push_back(footing);
  }
  for (const Group &group : children(root, "BOUNDARY_SETS")) {
    onlyNames(group, {"NAME", "KIND", "FOOTING"}, {});
    BoundarySet item;
    item.name = text(group, "NAME", true);
    item.kindName = text(group, "KIND");
    item.hasFooting = hasAttribute(group, "FOOTING");
    if (item.hasFooting) item.footing = int32Attribute(group, "FOOTING");
    P.sets.push_back(item);
  }

  {
    const Group group = child(root, "DOMAIN");
    onlyNames(group, {"TARGET", "EXTERIOR_LOAD_FREE", "GROUND_AXIS", "GROUND_COORDINATE"}, {"TRUNCATION_SETS", "SYMMETRY_SETS"});
    const i64 flag = int32Attribute(group, "EXTERIOR_LOAD_FREE");
    require(flag == 0 || flag == 1, "domain_target", "EXTERIOR_LOAD_FREE is 0 or 1");
    P.domain.exteriorLoadFree = flag == 1;
    P.domain.target = text(group, "TARGET");
    P.domain.hasGround = hasAttribute(group, "GROUND_AXIS") || hasAttribute(group, "GROUND_COORDINATE");
    if (P.domain.hasGround) {
      P.domain.groundAxis = text(group, "GROUND_AXIS");
      P.domain.groundCoordinate = realAttribute(group, "GROUND_COORDINATE");
    }
    const auto setIndices = [&](const char *name, std::vector<i64> &out) {
      if (!hasLink(group, name)) return;
      openDataset<i64>(group, name, {}).read(out);
      for (i64 i : out) require(i >= 0 && i < (i64)P.sets.size(), "h5_index", group.item(name));
    };
    setIndices("TRUNCATION_SETS", P.domain.truncationSets);
    setIndices("SYMMETRY_SETS", P.domain.symmetrySets);
  }

  P.recordArrays = text(root, "RECORD_ARRAYS");
  P.name = text(root, "NAME", true);
  P.unitsLength = text(root, "UNITS_LENGTH", true);
  P.unitsForce = text(root, "UNITS_FORCE", true);
  P.lengthScale = realAttribute(root, "LENGTH_SCALE");
  for (const Group &group : children(root, "QUERIES")) P.queries.push_back(readQuery(group, P.footings.size()));
  P.sha256 = text(root, "PROBLEM_SHA256");
  checkProvenance(root);
}

// --- the writer -----------------------------------------------------------------------------------------------------

void mustWork(bool ok, const std::string &what)
{
  if (!ok) throw std::runtime_error("cannot write " + what);
}

void writeText(hid_t root, const char *name, const std::string &value)
{
  Handle type(H5Tcopy(H5T_C_S1), H5Tclose);
  H5Tset_size(type, value.size() + 1);
  H5Tset_cset(type, H5T_CSET_UTF8);
  Handle space(H5Screate(H5S_SCALAR), H5Sclose);
  Handle a(H5Acreate2(root, name, type, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
  mustWork(a >= 0 && H5Awrite(a, type, value.c_str()) >= 0 && a.closeNow(), name);
}

void writeInteger(hid_t root, const char *name, hid_t type, i64 value)
{
  Handle space(H5Screate(H5S_SCALAR), H5Sclose);
  Handle a(H5Acreate2(root, name, type, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
  mustWork(a >= 0 && H5Awrite(a, H5T_NATIVE_INT64, &value) >= 0 && a.closeNow(), name);
}

template <class T> void writeDataset(hid_t root, const char *name, const std::vector<T> &values, hsize_t columns = 0)
{
  const T *tag = NULL;
  hsize_t dims[2] = {(hsize_t)values.size(), columns};
  if (columns > 0) dims[0] /= columns;
  if (dims[0] == 0) return;   // a dataset without rows is left out
  Handle space(H5Screate_simple(columns > 0 ? 2 : 1, dims, NULL), H5Sclose);
  Handle data(H5Dcreate2(root, name, fileType(tag), space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose);
  mustWork(data >= 0 && H5Dwrite(data, memoryType(tag), H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()) >= 0, name);
  mustWork(data.closeNow(), name);   // a small dataset reaches the disk only here, and H5Fclose would not tell
}

void writeContents(hid_t root, const ConicProgram &P)
{
  writeText(root, "FORMAT", PROGRAM_FORMAT);
  writeInteger(root, "FORMAT_VERSION", H5T_STD_I32LE, FILE_VERSION);
  writeInteger(root, "RECORD_VERSION", H5T_STD_I32LE, RECORD_VERSION);
  writeText(root, "PROBLEM_SHA256", P.problemSha256);
  writeText(root, "QUERY_ID", P.queryId);
  writeText(root, "BOUND", P.formulation->bound);
  writeText(root, "FORMULATION", P.formulation->id);
  writeInteger(root, "OBJECTIVE_SIGN", H5T_STD_I32LE, P.formulation->objectiveSign);
  writeInteger(root, "N_VARIABLES", H5T_STD_I64LE, P.nVariables);
  writeInteger(root, "N_ROWS", H5T_STD_I64LE, P.nRows);
  writeInteger(root, "N_ZERO", H5T_STD_I64LE, P.nZero);
  std::vector<i64> cones;
  for (const ConeBlock &block : P.cones) cones.insert(cones.end(), {block.dim, block.count});
  writeDataset(root, "CONES", cones, 2);
  writeDataset(root, "A_INDPTR", P.indptr);
  writeDataset(root, "A_INDICES", P.indices);
  writeDataset(root, "A_DATA", P.data);
  writeDataset(root, "B", P.b);
  writeDataset(root, "C", P.c);
}

}  // namespace

void readProblem(const std::string &path, Problem &problem)
{
  const Quiet quiet;
  problem = Problem();
  {
    Handle file(H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    if (file < 0) throw std::runtime_error("cannot open '" + path + "' as an HDF5 file");
    const Group root = {Handle(H5Gopen2(file, "/", H5P_DEFAULT), H5Gclose), "/"};
    readDocument(root, problem);
  }
  problem.validate();
}

void writeProgram(const std::string &path, const ConicProgram &program)
{
  const Quiet quiet;
  std::string partial = path + ".partial";
  for (int i = 2; !createNew(partial); i++) {   // another file keeps its name, and from here on this one is ours to delete
    if (!exists(partial)) throw std::runtime_error("cannot create '" + partial + "'");
    partial = path + ".partial" + std::to_string(i);
  }
  Handle file(H5Fcreate(partial.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT), H5Fclose);
  try {
    if (file < 0) throw std::runtime_error("cannot create '" + partial + "'");
    writeContents(file, program);
    mustWork(file.closeNow(), "'" + partial + "'");
    if (!renameToFree(partial, path))
      throw std::runtime_error(exists(path) ? "a file '" + path + "' appeared during the export; it is left as it is"
                                            : "cannot name the finished file '" + path + "'");
  } catch (...) {
    file.closeNow();   // Windows does not delete an open file
    removeFile(partial);
    throw;
  }
}

Occupant occupantOf(const std::string &path)
{
  if (!exists(path)) return Occupant::Nothing;
  const Quiet quiet;
  Handle file(H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
  if (file < 0) return Occupant::Other;
  const Group root = {Handle(H5Gopen2(file, "/", H5P_DEFAULT), H5Gclose), "/"};
  try {
    return text(root, "FORMAT") == PROGRAM_FORMAT ? Occupant::Program : Occupant::Other;
  } catch (const Refusal &) {
    return Occupant::Other;
  }
}

#endif  // _HDF5

}  // namespace ladruno_limit
