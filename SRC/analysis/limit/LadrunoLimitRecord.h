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
// LadrunoLimitRecord.h -- the canonical encoding of contract 15.1 (tests/limit_interface.md) for the hashes of a problem
// and of a result, and the JSON value that a result's solver settings are made of (WP-237f).

#ifndef LadrunoLimitRecord_h
#define LadrunoLimitRecord_h

#include "LadrunoLimitKernel.h"
#include "LadrunoLimitSha256.h"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace ladruno_limit {

// --- canonical encoding (contract 15.1) -----------------------------------------------------------------------------

inline void putU64(std::string &out, std::uint64_t v)
{
  for (int i = 0; i < 8; i++) out.push_back((char)((v >> (8 * i)) & 0xff));
}

inline std::string encNumber(double v)
{
  v += 0.0;   // negative zero hashes as zero
  std::uint64_t bits;
  std::memcpy(&bits, &v, 8);
  std::string out = "d";
  putU64(out, bits);
  return out;
}

inline std::string encNull() { return "n"; }
inline std::string encBool(bool v) { return v ? "t" : "f"; }

inline std::string encString(const std::string &s)
{
  std::string out = "s";
  putU64(out, s.size());
  return out + s;
}

inline std::string encList(const std::vector<std::string> &items)
{
  std::string out = "l";
  putU64(out, items.size());
  for (const std::string &item : items) out += item;
  return out;
}

// The keys of an object go in UTF-8 byte order, which is the order of std::map over std::string.
typedef std::map<std::string, std::string> Object;

inline std::string encObject(const Object &object)
{
  std::string out = "m";
  putU64(out, object.size());
  for (const auto &item : object) out += encString(item.first) + item.second;
  return out;
}

inline void hashHeader(Sha256 &sha, const char *name, const char *dtype, const std::vector<i64> &shape)
{
  std::string head = "a" + encString(name) + encString(dtype);
  putU64(head, shape.size());
  for (i64 n : shape) putU64(head, (std::uint64_t)n);
  sha.update(head.data(), head.size());
}

// Little-endian 8-byte values in blocks, so that no second copy of an array is made.
template <class T> void hashValues(Sha256 &sha, const std::vector<T> &values)
{
  unsigned char block[8 * 512];
  std::size_t used = 0;
  for (T value : values) {
    std::uint64_t bits;
    value += (T)0;   // negative zero hashes as zero
    std::memcpy(&bits, &value, 8);
    for (int i = 0; i < 8; i++) block[used++] = (unsigned char)((bits >> (8 * i)) & 0xff);
    if (used == sizeof(block)) {
      sha.update(block, used);
      used = 0;
    }
  }
  sha.update(block, used);
}

// --- a JSON value: one tree gives the text that is stored and the bytes that are hashed -------------------------------

class Json
{
public:
  Json() : kind(Null), truth(false), number(0.0) {}
  Json(bool v) : kind(Boolean), truth(v), number(0.0) {}
  Json(int v) : kind(Number), truth(false), number(v) {}
  Json(i64 v) : kind(Number), truth(false), number((double)v) {}
  Json(double v) : kind(Number), truth(false), number(v) {}
  Json(const char *v) : kind(Text), truth(false), number(0.0), string(v) {}
  Json(const std::string &v) : kind(Text), truth(false), number(0.0), string(v) {}
  static Json list() { Json j; j.kind = List; return j; }
  static Json object() { Json j; j.kind = Members; return j; }

  // An object's member, made when it is new. A null value becomes an object.
  Json &operator[](const std::string &key)
  {
    if (kind == Null) kind = Members;
    return members[key];
  }
  void push(const Json &item) { items.push_back(item); }

  std::string encoded() const
  {
    switch (kind) {
    case Boolean: return encBool(truth);
    case Number: return encNumber(number);
    case Text: return encString(string);
    case List: {
      std::vector<std::string> parts;
      for (const Json &item : items) parts.push_back(item.encoded());
      return encList(parts);
    }
    case Members: {
      Object parts;
      for (const auto &item : members) parts[item.first] = item.second.encoded();
      return encObject(parts);
    }
    default: return encNull();
    }
  }

  // 17 digits give every double back. The caller keeps infinities and NaN out: JSON has none.
  std::string text() const
  {
    switch (kind) {
    case Boolean: return truth ? "true" : "false";
    case Number: {
      char buffer[40];
      std::snprintf(buffer, sizeof(buffer), "%.17g", number);
      for (char *p = buffer; *p; p++)
        if (*p == ',') *p = '.';   // the decimal sign of the process's locale
      return buffer;
    }
    case Text: return quoted(string);
    case List: {
      std::string out = "[";
      for (std::size_t i = 0; i < items.size(); i++) out += (i ? ", " : "") + items[i].text();
      return out + "]";
    }
    case Members: {
      std::string out = "{";
      for (const auto &item : members) out += (out.size() > 1 ? ", " : "") + quoted(item.first) + ": " + item.second.text();
      return out + "}";
    }
    default: return "null";
    }
  }

private:
  static std::string quoted(const std::string &s)
  {
    std::string out = "\"";
    for (char c : s) {
      if (c == '"' || c == '\\') {
        out += '\\';
        out += c;
      } else if ((unsigned char)c < 0x20) {
        char buffer[8];
        std::snprintf(buffer, sizeof(buffer), "\\u%04x", (unsigned)(unsigned char)c);
        out += buffer;
      } else {
        out += c;
      }
    }
    return out + "\"";
  }

  enum Kind { Null, Boolean, Number, Text, List, Members } kind;
  bool truth;
  double number;
  std::string string;
  std::vector<Json> items;
  std::map<std::string, Json> members;
};

}  // namespace ladruno_limit

#endif
