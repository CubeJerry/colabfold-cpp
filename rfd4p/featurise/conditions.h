// `applyConditions`: a spec's `conditions:` written onto a real atom array.
//
// 🔴 THE SELECTIONS ARE EVALUATED AGAINST THE INPUT'S OWN RESIDUE NUMBERS, NOT THE ASSEMBLED
// ONES. `applyContig` renumbers every preserved segment from 1, so by the time conditions are
// applied the array no longer carries the numbers the job was written against. The reference
// swaps `res_id` for `originalResId` for the whole of this function and puts it back in a
// `finally` - so a condition naming residue 54 of the input means residue 54 OF THE INPUT, not
// whatever is 54th in the output. Getting this wrong silently conditions the wrong residues.
#pragma once
#include "atoms.h"
#include "selection.h"
#include <algorithm>
#include <cctype>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rfd4p {
namespace conditions {

using std::string;
using std::vector;

namespace detail {

inline size_t hashPosInt(int k) {
  uint32_t x = static_cast<uint32_t>(k);
  x ^= x >> 16;
  x *= 0x7feb352du;
  x ^= x >> 15;
  x *= 0x846ca68bu;
  x ^= x >> 16;
  return static_cast<size_t>(x);
}

inline size_t hashU64(uint64_t x) {
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 31;
  return static_cast<size_t>(x);
}

inline size_t nextPow2(size_t v) {
  size_t cap = 16;
  const size_t lim = std::numeric_limits<size_t>::max() >> 2;
  while (cap < v && cap <= (lim >> 1)) cap <<= 1;
  return cap;
}

inline uint64_t packOrderedPair(int a, int b) {
  const uint64_t hi = static_cast<uint64_t>(static_cast<uint32_t>(a) ^ 0x80000000u);
  const uint64_t lo = static_cast<uint64_t>(static_cast<uint32_t>(b) ^ 0x80000000u);
  return (hi << 32) | lo;
}

// Flat open-addressed hash table keyed by strictly positive ints (`key == 0` = empty).
template <class Value>
struct PosIntMap {
  struct Slot {
    int key = 0;
    Value val{};
  };
  vector<Slot> slots;
  size_t mask = 0;
  size_t used = 0;

  void init(size_t minCap = 16) {
    const size_t cap = nextPow2(minCap);
    slots.assign(cap, Slot{});
    mask = cap - 1;
    used = 0;
  }

  void grow() {
    const size_t lim = std::numeric_limits<size_t>::max() >> 2;
    const size_t newCap = (slots.size() <= (lim >> 1)) ? (slots.size() << 1) : slots.size();
    vector<Slot> old = std::move(slots);
    slots.assign(newCap, Slot{});
    mask = newCap - 1;
    for (const Slot& s : old) {
      if (s.key == 0) continue;
      size_t idx = hashPosInt(s.key) & mask;
      while (slots[idx].key != 0) idx = (idx + 1) & mask;
      slots[idx] = s;
    }
  }

  Value& getOrInsert(int key) {
    if (slots.empty()) init(16);
    if ((used + 1) * 2 > slots.size()) grow();
    size_t idx = hashPosInt(key) & mask;
    while (true) {
      Slot& s = slots[idx];
      if (s.key == key) return s.val;
      if (s.key == 0) {
        s.key = key;
        s.val = Value{};
        ++used;
        return s.val;
      }
      idx = (idx + 1) & mask;
    }
  }

  const Value* find(int key) const {
    if (slots.empty()) return nullptr;
    size_t idx = hashPosInt(key) & mask;
    while (true) {
      const Slot& s = slots[idx];
      if (s.key == key) return &s.val;
      if (s.key == 0) return nullptr;
      idx = (idx + 1) & mask;
    }
  }
};

struct NewGroupState {
  size_t count = 0;
  int mappedOld = 0;  // 0 = unseen, >0 = sole positive old id, -1 = invalid/mixed
};

struct U64RankMap {
  struct Slot {
    uint64_t key = 0;
    size_t rankPlus1 = 0;  // 0 = empty
  };
  vector<Slot> slots;
  size_t mask = 0;

  bool build(const vector<uint64_t>& uniq) {
    const size_t lim = std::numeric_limits<size_t>::max() >> 3;
    if (uniq.size() > lim) return false;
    const size_t cap = nextPow2(uniq.size() * 2);
    if (cap < uniq.size() * 2) return false;
    slots.assign(cap, Slot{});
    mask = cap - 1;
    for (size_t r = 0; r < uniq.size(); ++r) {
      size_t idx = hashU64(uniq[r]) & mask;
      while (slots[idx].rankPlus1 != 0) idx = (idx + 1) & mask;
      slots[idx].key = uniq[r];
      slots[idx].rankPlus1 = r + 1;
    }
    return true;
  }

  int lookup(uint64_t k) const {
    size_t idx = hashU64(k) & mask;
    while (true) {
      const Slot& s = slots[idx];
      if (s.rankPlus1 != 0 && s.key == k) return static_cast<int>(s.rankPlus1 - 1);
      idx = (idx + 1) & mask;
    }
  }
};

inline bool ieqTrue(const string& v) {
  return v.size() == 4 &&
         std::tolower(static_cast<unsigned char>(v[0])) == 't' &&
         std::tolower(static_cast<unsigned char>(v[1])) == 'r' &&
         std::tolower(static_cast<unsigned char>(v[2])) == 'u' &&
         std::tolower(static_cast<unsigned char>(v[3])) == 'e';
}

inline bool ieqFalse(const string& v) {
  return v.size() == 5 &&
         std::tolower(static_cast<unsigned char>(v[0])) == 'f' &&
         std::tolower(static_cast<unsigned char>(v[1])) == 'a' &&
         std::tolower(static_cast<unsigned char>(v[2])) == 'l' &&
         std::tolower(static_cast<unsigned char>(v[3])) == 's' &&
         std::tolower(static_cast<unsigned char>(v[4])) == 'e';
}

inline bool finite3(const double* v) {
  return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

inline bool unset3(const double* v) {
  return std::isnan(v[0]) && std::isnan(v[1]) && std::isnan(v[2]);
}

enum class Dtype { Coord, Seq, Bool, Enum, Centroid, Cath, Int, Float, Other };

inline Dtype classifyDtype(std::string_view dt) {
  if (dt == "coord") return Dtype::Coord;
  if (dt == "seq") return Dtype::Seq;
  if (dt == "bool") return Dtype::Bool;
  if (dt == "enum") return Dtype::Enum;
  if (dt == "centroid") return Dtype::Centroid;
  if (dt == "cath") return Dtype::Cath;
  if (dt == "int") return Dtype::Int;
  if (dt == "float") return Dtype::Float;
  return Dtype::Other;
}

}  // namespace detail

struct Entry {
  string select;
  string group;
  bool hasGroup = false;
  size_t keys = 0;   // how many fields the entry named, which `C_CRDGRP` holds to `select` alone
};
// 🔴 INSERTION ORDER, NOT SORTED. Two arms of one condition can touch the same atoms - a
// `C_CRD` with a `true` arm over a chain and a `false` arm over two of its residues is exactly
// that - and the LAST one applied wins. The reference walks the JSON object, which is insertion
// order; a `std::map` sorts, so "false" came before "true" and the false arm was overwritten
// instead of overwriting. Measured: 48 coordinates and 16 groups wrong on every structure.
using Arms = vector<std::pair<string, vector<Entry>>>;   // condition value -> entries, in order
using Spec = vector<std::pair<string, Arms>>;            // annotation name -> arms, in order

inline bool coerceBool(const string& v, const char* what) {
  if (detail::ieqTrue(v)) return true;
  if (detail::ieqFalse(v)) return false;
  fprintf(stderr, "%s: expected a boolean condition value (true/false), got '%s'\n", what,
          v.c_str());
  exit(1);
}

/** `getDefaultCoordinateGroups`: 0 where the conditioned coordinate is finite, -1 where not. */
inline vector<int> defaultCoordinateGroups(const atoms::AtomArray& a) {
  const size_t n = a.n();
  vector<int> groups(n, -1);
  auto it = a.ann.floats.find("condition_coordinate_1_atom");
  if (it == a.ann.floats.end() || it->second.size() != n * 3) return groups;
  const double* const crd = it->second.data();
  int* const dst = groups.data();
  for (size_t i = 0; i < n; ++i) {
    if (detail::finite3(crd + i * 3)) dst[i] = 0;
  }
  return groups;
}

/** `CoordinateGroup.set_annotation`'s checks, as spec.js's `assertCoordinateGroups` has them. */
inline void assertCoordinateGroups(atoms::AtomArray& a, const vector<int>& groups,
                                   const vector<int>& old) {
  const size_t n = a.n();
  auto refuse = [](const char* why) {
    fprintf(stderr, "%s\n", why);
    exit(1);
  };
  auto it = a.ann.floats.find("condition_coordinate_1_atom");
  const vector<double>* absolute =
      it != a.ann.floats.end() && it->second.size() == n * 3 ? &it->second : nullptr;
  const int* const grpPtr = groups.data();
  if (absolute) {
    const double* const absPtr = absolute->data();
    bool group0Mismatch = false;
    // Preserve exact refusal precedence: check mixed finite/NaN across all atoms first,
    // and only refuse on group-0 mismatch if every atom's absolute coordinates are valid.
    for (size_t i = 0; i < n; ++i) {
      const double* const v = absPtr + i * 3;
      const bool fin = detail::finite3(v);
      if (!fin) {
        if (!detail::unset3(v)) {
          refuse("Absolute coordinate targets must be entirely finite or entirely unset (NaN) per atom.");
        }
        if (grpPtr[i] == 0) group0Mismatch = true;
      } else if (grpPtr[i] != 0) {
        group0Mismatch = true;
      }
    }
    if (group0Mismatch) {
      refuse("Coordinate group 0 must match absolute coordinate conditioning; modify C_CRD first.");
    }
  } else {
    for (size_t i = 0; i < n; ++i) {
      if (grpPtr[i] == 0) {
        refuse("Coordinate group 0 must match absolute coordinate conditioning; modify C_CRD first.");
      }
    }
  }
  auto pit = a.ann.floats.find("condition_InternalCoordinate_1_atom");
  if (pit == a.ann.floats.end() || pit->second.size() != n * 3 || n == 0) return;

  const int* const oldPtr = old.data();
  double* const ic = pit->second.data();

  // Single linear pass to detect fast paths and value ranges.
  bool allEqual = (&groups == &old);
  bool anyPosNew = false;
  int maxNew = 0;
  int maxOld = 0;
  if (allEqual) {
    for (size_t i = 0; i < n; ++i) {
      if (grpPtr[i] <= 0) {
        ic[i * 3] = NAN;
        ic[i * 3 + 1] = NAN;
        ic[i * 3 + 2] = NAN;
      }
    }
    return;
  }
  allEqual = true;
  for (size_t i = 0; i < n; ++i) {
    const int g = grpPtr[i];
    const int o = oldPtr[i];
    if (g != o) allEqual = false;
    if (g > 0) {
      anyPosNew = true;
      if (g > maxNew) maxNew = g;
    }
    if (o > 0 && o > maxOld) maxOld = o;
  }
  if (!anyPosNew) {
    for (size_t i = 0; i < n * 3; ++i) ic[i] = NAN;
    return;
  }
  if (allEqual) {
    for (size_t i = 0; i < n; ++i) {
      if (grpPtr[i] <= 0) {
        ic[i * 3] = NAN;
        ic[i * 3 + 1] = NAN;
        ic[i * 3 + 2] = NAN;
      }
    }
    return;
  }

  // A new positive group `g` preserves its saved internal coordinates iff every atom with
  // `groups[i] == g` shares one positive `old[i] == p` AND `|S_new(g)| == |S_old(p)|`
  // (since S_new(g) is then a subset of S_old(p) of equal cardinality).
  const size_t denseCap = std::min<size_t>(
      std::max<size_t>(n <= (std::numeric_limits<size_t>::max() >> 2) ? n * 4 : 65536, 256),
      65536);
  if (static_cast<size_t>(maxNew) <= denseCap && static_cast<size_t>(maxOld) <= denseCap) {
    const size_t newSz = static_cast<size_t>(maxNew) + 1;
    const size_t oldSz = static_cast<size_t>(maxOld) + 1;
    vector<size_t> oldCount(oldSz, 0);
    vector<size_t> newCount(newSz, 0);
    vector<int> mappedOld(newSz, 0);
    for (size_t i = 0; i < n; ++i) {
      const int o = oldPtr[i];
      if (o > 0) ++oldCount[static_cast<size_t>(o)];
      const int g = grpPtr[i];
      if (g > 0) {
        const size_t gu = static_cast<size_t>(g);
        ++newCount[gu];
        int& m = mappedOld[gu];
        if (o <= 0) m = -1;
        else if (m == 0) m = o;
        else if (m != o) m = -1;
      }
    }
    for (size_t g = 1; g < newSz; ++g) {
      const int m = mappedOld[g];
      mappedOld[g] = (m > 0 && newCount[g] == oldCount[static_cast<size_t>(m)]) ? 1 : 0;
    }
    for (size_t i = 0; i < n; ++i) {
      const int g = grpPtr[i];
      if (g <= 0 || !mappedOld[static_cast<size_t>(g)]) {
        ic[i * 3] = NAN;
        ic[i * 3 + 1] = NAN;
        ic[i * 3 + 2] = NAN;
      }
    }
    return;
  }

  detail::PosIntMap<size_t> oldMap;
  detail::PosIntMap<detail::NewGroupState> newMap;
  for (size_t i = 0; i < n; ++i) {
    const int o = oldPtr[i];
    if (o > 0) ++oldMap.getOrInsert(o);
    const int g = grpPtr[i];
    if (g > 0) {
      detail::NewGroupState& st = newMap.getOrInsert(g);
      ++st.count;
      if (o <= 0) st.mappedOld = -1;
      else if (st.mappedOld == 0) st.mappedOld = o;
      else if (st.mappedOld != o) st.mappedOld = -1;
    }
  }
  for (auto& s : newMap.slots) {
    if (s.key == 0) continue;
    const int m = s.val.mappedOld;
    const size_t* oc = (m > 0) ? oldMap.find(m) : nullptr;
    s.val.mappedOld = (oc && *oc == s.val.count) ? 1 : 0;
  }
  for (size_t i = 0; i < n; ++i) {
    const int g = grpPtr[i];
    if (g <= 0) {
      ic[i * 3] = NAN;
      ic[i * 3 + 1] = NAN;
      ic[i * 3 + 2] = NAN;
      continue;
    }
    const detail::NewGroupState* st = newMap.find(g);
    if (!st || !st->mappedOld) {
      ic[i * 3] = NAN;
      ic[i * 3 + 1] = NAN;
      ic[i * 3 + 2] = NAN;
    }
  }
}

/**
 * `separate_coordinate_groups` (spec.js): each input's internal-coordinate groups renumbered into
 * one namespace, so two files' group 1 do not become one rigid group. In place.
 */
inline void separateCoordinateGroups(vector<atoms::AtomArray>& arrays) {
  int next = 1;
  for (atoms::AtomArray& a : arrays) {
    const size_t n = a.n();
    auto have = a.ann.ints.find("condition_CoordinateGroup_1_atom");
    auto intcrd = a.ann.floats.find("condition_InternalCoordinate_1_atom");
    const bool hasIntCrd = intcrd != a.ann.floats.end() && intcrd->second.size() == n * 3;
    if (have == a.ann.ints.end()) {
      // `defaultCoordinateGroups` only emits -1 and 0 (never > 0), so no group is renumbered
      // and `next` does not advance; only the internal-coordinate invariant can trigger.
      if (hasIntCrd) {
        const double* const ic = intcrd->second.data();
        for (size_t i = 0; i < n * 3; ++i) {
          if (std::isfinite(ic[i])) {
            fprintf(stderr, "Internal coordinate targets exist outside internal coordinate groups.\n");
            exit(1);
          }
        }
      }
      continue;
    }
    vector<int>& groups = have->second;
    const size_t m = groups.size();
    int* const grpPtr = groups.data();
    if (hasIntCrd) {
      const double* const ic = intcrd->second.data();
      for (size_t i = 0; i < n; ++i) {
        if (grpPtr[i] > 0) continue;
        if (std::isfinite(ic[i * 3]) || std::isfinite(ic[i * 3 + 1]) ||
            std::isfinite(ic[i * 3 + 2])) {
          fprintf(stderr, "Internal coordinate targets exist outside internal coordinate groups.\n");
          exit(1);
        }
      }
    }
    int maxPos = 0;
    bool anyPos = false;
    for (size_t i = 0; i < m; ++i) {
      const int g = grpPtr[i];
      if (g > 0) {
        anyPos = true;
        if (g > maxPos) maxPos = g;
      }
    }
    if (!anyPos) continue;

    const size_t rewriteN = std::min(n, m);
    const size_t denseCap = std::min<size_t>(
        std::max<size_t>(m <= (std::numeric_limits<size_t>::max() >> 2) ? m * 4 : 65536, 256),
        65536);
    if (static_cast<size_t>(maxPos) <= denseCap) {
      vector<int> remap(static_cast<size_t>(maxPos) + 1, 0);
      for (size_t i = 0; i < m; ++i) {
        const int g = grpPtr[i];
        if (g > 0) remap[static_cast<size_t>(g)] = 1;
      }
      bool changed = false;
      for (size_t g = 1; g < remap.size(); ++g) {
        if (remap[g]) {
          if (next != static_cast<int>(g)) changed = true;
          remap[g] = next++;
        }
      }
      if (changed) {
        for (size_t i = 0; i < rewriteN; ++i) {
          const int g = grpPtr[i];
          if (g > 0) grpPtr[i] = remap[static_cast<size_t>(g)];
        }
      }
    } else {
      vector<int> ids;
      int prev = 0;
      for (size_t i = 0; i < m; ++i) {
        const int g = grpPtr[i];
        if (g > 0 && g != prev) {
          ids.push_back(g);
          prev = g;
        }
      }
      std::sort(ids.begin(), ids.end());
      ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
      const int baseNext = next;
      next += static_cast<int>(ids.size());
      if (ids.size() <= 256 || ids.size() > (std::numeric_limits<size_t>::max() >> 3)) {
        int lastG = 0;
        int lastMapped = 0;
        for (size_t i = 0; i < rewriteN; ++i) {
          const int g = grpPtr[i];
          if (g <= 0) continue;
          if (g != lastG) {
            lastG = g;
            const auto it = std::lower_bound(ids.begin(), ids.end(), g);
            lastMapped = baseNext + static_cast<int>(it - ids.begin());
          }
          grpPtr[i] = lastMapped;
        }
      } else {
        detail::PosIntMap<int> remapMap;
        remapMap.init(ids.size() * 2);
        for (size_t k = 0; k < ids.size(); ++k) {
          remapMap.getOrInsert(ids[k]) = baseNext + static_cast<int>(k);
        }
        int lastG = 0;
        int lastMapped = 0;
        for (size_t i = 0; i < rewriteN; ++i) {
          const int g = grpPtr[i];
          if (g <= 0) continue;
          if (g != lastG) {
            lastG = g;
            const int* mapped = remapMap.find(g);
            lastMapped = mapped ? *mapped : g;
          }
          grpPtr[i] = lastMapped;
        }
      }
    }
  }
}

// `set_cath_condition` (shared/rfd4p/conditions.js `normalizeCatLabel`): a C.A.T label from the
// model's own vocabulary - `x.x.x`, `C.x.x`, `C.A.x` or `C.A.T` - with a fourth `.x` accepted and
// dropped, stored with a trailing `.x`. This appended `.x` to anything, so `3.40.50.20` became a
// five-field code and a typo became a label nothing maps.
inline string normalizeCatLabel(const string& value) {
  std::string_view sv(value);
  std::string_view parts[5];
  size_t nparts = 0;
  size_t at = 0;
  while (nparts < 5) {
    const size_t dot = sv.find('.', at);
    parts[nparts++] =
        (dot == std::string_view::npos) ? sv.substr(at) : sv.substr(at, dot - at);
    if (dot == std::string_view::npos) break;
    at = dot + 1;
  }
  if (nparts == 4 && parts[3] == "x") {
    sv.remove_suffix(2);
    nparts = 3;
  }
  bool valid = (sv == "x.x.x");
  if (!valid && nparts == 3) {
    if (parts[1] == "x" && parts[2] == "x" &&
        tables::CATH_C.count(string(parts[0].data(), parts[0].size()))) {
      valid = true;
    }
    if (!valid && parts[2] == "x") {
      const std::string_view ca = sv.substr(0, parts[0].size() + 1 + parts[1].size());
      if (tables::CATH_A.count(string(ca.data(), ca.size()))) valid = true;
    }
    if (!valid && tables::CATH_T.count(string(sv.data(), sv.size()))) {
      valid = true;
    }
  }
  if (!valid) {
    fprintf(stderr, "Unknown CAT label '%s'; choose a C/A/T label from the model vocabulary, or "
                    "'x.x.x' to clear.\n", value.c_str());
    exit(1);
  }
  string out;
  out.reserve(sv.size() + 2);
  out.append(sv.data(), sv.size());
  out.append(".x", 2);
  return out;
}

inline bool isBooleanText(const string& v) {
  return detail::ieqTrue(v) || detail::ieqFalse(v);
}

inline void applyConditions(atoms::AtomArray& a, const Spec& conditions,
                            const vector<int>& originalResId) {
  const size_t n = a.n();
  // 🔴 UPSTREAM'S CHECKS BEFORE ANYTHING IS WRITTEN (`condition_spec._apply_conditions`; spec.js
  // has the same), in its words: a direct `C_INTCRD`, a two-body name, a pipeline annotation, and
  // a `C_CRDGRP` value that is not a positive group id or entries naming more than `select`.
  for (const auto& [annotationName, values] : conditions) {
    auto it = tables::CONDITION_REGISTRY.find(annotationName);
    if (it == tables::CONDITION_REGISTRY.end()) continue;   // refused by name below
    const std::string_view dtype(it->second.dtype);
    if (dtype == "intcrd") {
      fprintf(stderr, "C_INTCRD is a saved payload; edit C_CRDGRP instead.\n");
      exit(1);
    }
    if (dtype == "twobody") {
      fprintf(stderr, "'%s' resolves to 'basepair', a 2-body condition -- condition_spec has no "
                      "selection-pair grammar, so only 1-body conditions (per-atom or per-residue) "
                      "can be set here.\n", annotationName.c_str());
      exit(1);
    }
    if (dtype == "internal") {
      fprintf(stderr, "'%s' names %s, which the pipeline writes itself; this port does not take "
                      "it from a job.\n", annotationName.c_str(), it->second.fullName);
      exit(1);
    }
    if (dtype == "crdgrp") {
      for (const auto& [value, entries] : values) {
        if (value != "null" && !value.empty()) {
          bool digits = true;
          for (char c : value) {
            if (!std::isdigit(static_cast<unsigned char>(c))) {
              digits = false;
              break;
            }
          }
          const long v = digits && value.size() < 9 ? atol(value.c_str()) : -1;
          if (!digits || !(v > 0 && v <= 32767)) {
            fprintf(stderr, "C_CRDGRP requires an integer ID from 1 to 32767; reserved IDs are not "
                            "editable.\n");
            exit(1);
          }
        }
        for (const Entry& e : entries) {
          if (e.keys != 1 || e.select.empty()) {
            fprintf(stderr, "C_CRDGRP entries must contain only select; the value is the group "
                            "ID.\n");
            exit(1);
          }
        }
      }
    }
  }
  const bool swappedResId = originalResId.size() == n && &originalResId != &a.site.resId;
  vector<int> realResId;
  if (swappedResId) {
    realResId = std::move(a.site.resId);
    a.site.resId = originalResId;
  }
  // 🔴 ORDERED, because a later group's id depends on how many came before it.
  vector<std::pair<string, vector<int>>> pendingIndexGroups;
  std::unordered_map<string, size_t> pendingIdxMap;
  vector<int> beforeScratch;

  for (const auto& [annotationName, values] : conditions) {
    // The registry, then the `C_SEQ_PROB_<token>` family (`resolveConditionSpec`):
    // upstream registers one sequence-probability condition per standard residue, under names
    // a fixed table does not hold.
    string full, dtypeStr, enumName;
    double resolvedDefault = 0;
    const auto specIt = tables::CONDITION_REGISTRY.find(annotationName);
    if (specIt != tables::CONDITION_REGISTRY.end()) {
      const auto& c = specIt->second;
      full = c.fullName;
      dtypeStr = c.dtype;
      enumName = c.enumName;
      if (c.defaultIsNum) resolvedDefault = c.defaultNum;
    } else {
      try {
        const selection::query::Resolved r = selection::query::resolve(annotationName);
        full = r.fullName;
        dtypeStr = r.dtype;
        if (r.def.t == selection::query::Q::NUM) resolvedDefault = r.def.d;
      } catch (const std::exception&) {
        fprintf(stderr, "condition '%s' is not in the registry\n", annotationName.c_str());
        exit(1);
      }
    }
    auto annSpec = tables::ANNOTATIONS_1BODY.find(full);
    // A column the table does not describe takes the condition's own default: NaN for a
    // sequence probability, which is "unspecified" - a 0 there would constrain every residue.
    const double fallback =
        annSpec == tables::ANNOTATIONS_1BODY.end() ? resolvedDefault : annSpec->second.fallback;
    const string fallbackText =
        annSpec == tables::ANNOTATIONS_1BODY.end() ? string() : string(annSpec->second.text);

    if (dtypeStr == "crdgrp") {
      // 🔴 A COORDINATE GROUP IS ASSIGNED OVER THE WHOLE CONDITION AT ONCE and `null` means
      // "back to the default", which is 0 where the coordinate is conditioned and -1 where it
      // is not - not the literal -1, and not zero.
      auto grpIt = a.ann.ints.find(full);
      if (grpIt == a.ann.ints.end()) {
        grpIt = a.ann.ints.emplace(full, defaultCoordinateGroups(a)).first;
      }
      vector<int> groups = grpIt->second;
      const auto absIt = a.ann.floats.find("condition_coordinate_1_atom");
      const double* const absPtr =
          (absIt != a.ann.floats.end() && absIt->second.size() == n * 3) ? absIt->second.data()
                                                                         : nullptr;
      for (const auto& [value, entries] : values) {
        const bool isDefault = value.empty() || value == "null";
        const int parsedGroup = isDefault ? 0 : atoi(value.c_str());
        for (const Entry& e : entries) {
          const vector<uint8_t> mask = selection::evalSelection(a, e.select);
          const uint8_t* const mp = mask.data();
          int* const dst = groups.data();
          if (isDefault) {
            if (absPtr) {
              for (size_t i = 0; i < n; ++i) {
                if (mp[i]) dst[i] = detail::finite3(absPtr + i * 3) ? 0 : -1;
              }
            } else {
              for (size_t i = 0; i < n; ++i) {
                if (mp[i]) dst[i] = -1;
              }
            }
          } else {
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = parsedGroup;
            }
          }
        }
      }
      assertCoordinateGroups(a, groups, grpIt->second);
      grpIt->second = std::move(groups);
      continue;
    }

    const detail::Dtype dt = detail::classifyDtype(dtypeStr);
    const bool isCondIdx = (full == "condition_index_1_residue");

    for (const auto& [value, entries] : values) {
      vector<std::pair<string, vector<int>>> groupedIndices;
      std::unordered_map<string, size_t> groupedIdxMap;

      bool condIdxChecked = false;
      bool unindexedGroup = false;
      bool valueParsed = false;
      bool boolVal = false;
      int intVal = 0;
      double floatVal = 0.0;
      double centroidParts[3] = {0.0, 0.0, 0.0};
      string cathVal;

      vector<int>* intCol = nullptr;
      vector<double>* floatCol = nullptr;
      vector<string>* strCol = nullptr;

      for (const Entry& e : entries) {
        const vector<uint8_t> mask = selection::evalSelection(a, e.select);
        const uint8_t* const mp = mask.data();

        if (!condIdxChecked) {
          unindexedGroup = isCondIdx && !coerceBool(value, annotationName.c_str());
          condIdxChecked = true;
        }
        if (!unindexedGroup && e.hasGroup) {
          fprintf(stderr, "%s: `group:` is only meaningful for C_IDX (value false), not \"%s\".\n",
                  annotationName.c_str(), value.c_str());
          exit(1);
        }
        if (unindexedGroup) {
          if (!e.hasGroup) {
            fprintf(stderr, "%s: value %s requires a 'group:' field alongside 'select:'\n",
                    annotationName.c_str(), value.c_str());
            exit(1);
          }
          size_t slot = 0;
          auto git = groupedIdxMap.find(e.group);
          if (git == groupedIdxMap.end()) {
            slot = groupedIndices.size();
            groupedIdxMap.emplace(e.group, slot);
            groupedIndices.push_back({e.group, {}});
          } else {
            slot = git->second;
          }
          auto& dst = groupedIndices[slot].second;
          for (size_t i = 0; i < n; ++i) {
            if (mp[i]) dst.push_back(static_cast<int>(i));
          }
          continue;
        }

        switch (dt) {
          case detail::Dtype::Coord: {
            if (!valueParsed) {
              boolVal = coerceBool(value, annotationName.c_str());
              auto fit = a.ann.floats.find(full);
              if (fit == a.ann.floats.end()) {
                fit = a.ann.floats.emplace(full, vector<double>(n * 3, NAN)).first;
              }
              floatCol = &fit->second;
              valueParsed = true;
            }
            const bool active = boolVal;
            double* const crdPtr = floatCol->data();
            if (active) {
              const double* const sx = a.site.x.data();
              const double* const sy = a.site.y.data();
              const double* const sz = a.site.z.data();
              for (size_t i = 0; i < n; ++i) {
                if (!mp[i]) continue;
                crdPtr[i * 3] = sx[i];
                crdPtr[i * 3 + 1] = sy[i];
                crdPtr[i * 3 + 2] = sz[i];
              }
            } else {
              for (size_t i = 0; i < n; ++i) {
                if (!mp[i]) continue;
                crdPtr[i * 3] = NAN;
                crdPtr[i * 3 + 1] = NAN;
                crdPtr[i * 3 + 2] = NAN;
              }
            }
            // 🔴 AND THE COORDINATE GROUP IS RE-SYNCED, because `condition_coordinate` having
            // changed moves what the DEFAULT group is - but only where the condition was turned
            // ON, or where the group was not already a positive one somebody chose.
            auto grpIt = a.ann.ints.find("condition_CoordinateGroup_1_atom");
            if (grpIt == a.ann.ints.end()) {
              grpIt = a.ann.ints
                          .emplace("condition_CoordinateGroup_1_atom", defaultCoordinateGroups(a))
                          .first;
              // `set_absolute_coordinate_conditioning` (spec.js has the note).
              assertCoordinateGroups(a, grpIt->second, grpIt->second);
            } else {
              vector<int>& crdGrp = grpIt->second;
              const auto absIt = a.ann.floats.find("condition_coordinate_1_atom");
              const double* const absPtr =
                  (absIt != a.ann.floats.end() && absIt->second.size() == n * 3)
                      ? absIt->second.data()
                      : nullptr;
              const auto pit = a.ann.floats.find("condition_InternalCoordinate_1_atom");
              const bool needBefore = pit != a.ann.floats.end() && pit->second.size() == n * 3;
              bool changed = false;
              int* const cgPtr = crdGrp.data();
              for (size_t i = 0; i < n; ++i) {
                if (!mp[i]) continue;
                if (active || cgPtr[i] <= 0) {
                  const int defVal = (absPtr && detail::finite3(absPtr + i * 3)) ? 0 : -1;
                  if (cgPtr[i] != defVal) {
                    if (needBefore && !changed) {
                      beforeScratch = crdGrp;
                      changed = true;
                    }
                    cgPtr[i] = defVal;
                  }
                }
              }
              assertCoordinateGroups(a, crdGrp, (needBefore && changed) ? beforeScratch : crdGrp);
            }
            break;
          }
          case detail::Dtype::Seq: {
            // 🔴 TRUE OR FALSE AND NOTHING ELSE: a sequence condition copies the residue's own
            // identity (upstream's `ground_truth_value`) or masks it. This also took a literal
            // residue name - `C_SEQ: {ALA: ...}` - which upstream refuses as not a boolean.
            if (!valueParsed) {
              auto sit = a.ann.strings.find(full);
              if (sit == a.ann.strings.end()) {
                sit = a.ann.strings.emplace(full, vector<string>(n, "<M>")).first;
              }
              strCol = &sit->second;
              boolVal = coerceBool(value, annotationName.c_str());
              valueParsed = true;
            }
            vector<string>& seq = *strCol;
            if (boolVal) {
              for (size_t i = 0; i < n; ++i) {
                if (mp[i]) seq[i] = a.site.resName[i];
              }
            } else {
              const string kMask("<M>", 3);
              for (size_t i = 0; i < n; ++i) {
                if (mp[i]) seq[i] = kMask;
              }
            }
            break;
          }
          case detail::Dtype::Bool: {
            if (!valueParsed) {
              auto iit = a.ann.ints.find(full);
              if (iit == a.ann.ints.end()) {
                iit = a.ann.ints.emplace(full, vector<int>(n, static_cast<int>(fallback))).first;
              }
              intCol = &iit->second;
              intVal = coerceBool(value, annotationName.c_str()) ? 1 : 0;
              valueParsed = true;
            }
            int* const dst = intCol->data();
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = intVal;
            }
            break;
          }
          case detail::Dtype::Enum: {
            if (!valueParsed) {
              auto iit = a.ann.ints.find(full);
              if (iit == a.ann.ints.end()) {
                iit = a.ann.ints.emplace(full, vector<int>(n, static_cast<int>(fallback))).first;
              }
              intCol = &iit->second;
              int enumVal = 0;
              const size_t start = (!value.empty() && value[0] == '-') ? 1u : 0u;
              bool numeric = start < value.size();
              for (size_t k = start; k < value.size(); ++k) {
                if (!std::isdigit(static_cast<unsigned char>(value[k]))) {
                  numeric = false;
                  break;
                }
              }
              if (numeric) {
                // `coerce_enum_value`: an integer must BE a member's value.
                auto [ptr, ec] = std::from_chars(value.data(), value.data() + value.size(), enumVal);
                if (ec != std::errc{} || ptr != value.data() + value.size()) {
                  fprintf(stderr, "Invalid enum value %s for %s\n", value.c_str(),
                          annotationName.c_str());
                  exit(1);
                }
                auto members = tables::CONDITION_ENUMS.find(enumName);
                bool member = false;
                if (members != tables::CONDITION_ENUMS.end()) {
                  for (const auto& [name, v] : members->second) {
                    if (v == enumVal) {
                      member = true;
                      break;
                    }
                  }
                }
                if (!member) {
                  fprintf(stderr, "Invalid enum value %s for %s\n", value.c_str(),
                          annotationName.c_str());
                  exit(1);
                }
              } else {
                auto members = tables::CONDITION_ENUMS.find(enumName);
                if (members == tables::CONDITION_ENUMS.end()) {
                  fprintf(stderr, "condition '%s' names enum '%s', which is not a table here\n",
                          annotationName.c_str(), enumName.c_str());
                  exit(1);
                }
                auto hit = members->second.find(value);
                if (hit == members->second.end()) {
                  fprintf(stderr, "Invalid enum value %s for %s\n", value.c_str(),
                          annotationName.c_str());
                  exit(1);
                }
                enumVal = hit->second;
              }
              intVal = enumVal;
              valueParsed = true;
            }
            int* const dst = intCol->data();
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = intVal;
            }
            break;
          }
          case detail::Dtype::Centroid: {
            if (!valueParsed) {
              auto fit = a.ann.floats.find(full);
              if (fit == a.ann.floats.end()) {
                fit = a.ann.floats.emplace(full, vector<double>(n * 3, NAN)).first;
              }
              floatCol = &fit->second;
              vector<double> parts;
              bool ok = true;
              for (const string& p : selection::splitTopLevel(value, ',')) {
                const string t = selection::trim(p);
                char* end = nullptr;
                const double v = strtod(t.c_str(), &end);
                if (t.empty() || !end || *end != '\0' || !std::isfinite(v)) ok = false;
                parts.push_back(v);
              }
              // 🔴 EXACTLY THREE, AS UPSTREAM'S `parse_centroid_value` REQUIRES. Fewer was refused
              // here as a deliberate divergence from the page, which stored `slice(0, 3)` - two
              // numbers as a two-element "point" - and more were truncated on both sides. Upstream
              // refuses anything but three, and now so do both ports.
              if (parts.size() != 3 || !ok) {
                fprintf(stderr, "ChainCentroid value must have exactly 3 components (x, y, z), got "
                                "'%s'.\n", value.c_str());
                exit(1);
              }
              centroidParts[0] = parts[0];
              centroidParts[1] = parts[1];
              centroidParts[2] = parts[2];
              valueParsed = true;
            }
            double* const dst = floatCol->data();
            const double p0 = centroidParts[0];
            const double p1 = centroidParts[1];
            const double p2 = centroidParts[2];
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) {
                dst[i * 3] = p0;
                dst[i * 3 + 1] = p1;
                dst[i * 3 + 2] = p2;
              }
            }
            break;
          }
          case detail::Dtype::Cath: {
            // `set_cath_condition`: a label from the model's vocabulary, see `normalizeCatLabel`.
            // (This appended `.x` to whatever it was given, as the page did - so `3.40.50.20`
            // became a five-field code and a one-level `3` became `3.x`, both labels upstream
            // refuses and nothing maps.)
            if (!valueParsed) {
              auto sit = a.ann.strings.find(full);
              if (sit == a.ann.strings.end()) {
                sit = a.ann.strings.emplace(full, vector<string>(n, "x.x.x.x")).first;
              }
              strCol = &sit->second;
              cathVal = normalizeCatLabel(value);
              valueParsed = true;
            }
            vector<string>& dst = *strCol;
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = cathVal;
            }
            break;
          }
          case detail::Dtype::Int: {   // C_IDXGRP: the atoms not selected keep their default groups
            if (!valueParsed) {
              int group = 0;
              const auto [ptr, ec] =
                  std::from_chars(value.data(), value.data() + value.size(), group);
              if (ec != std::errc{} || ptr != value.data() + value.size() ||
                  std::to_string(group) != value) {
                fprintf(stderr, "%s takes a group number, not \"%s\".\n", annotationName.c_str(),
                        value.c_str());
                exit(1);
              }
              auto iit = a.ann.ints.find(full);
              if (iit == a.ann.ints.end()) {
                iit = a.ann.ints.emplace(full, atoms::defaultIndexGroups(a)).first;
              }
              intCol = &iit->second;
              intVal = group;
              valueParsed = true;
            }
            int* const dst = intCol->data();
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = intVal;
            }
            break;
          }
          case detail::Dtype::Float: {
            // A number, which a boolean is not and NaN is not either (`Number('abc')` wrote NaN,
            // which for a sequence probability means "unspecified", silently).
            if (!valueParsed) {
              const string num = selection::trim(value);   // `Number()` ignores surrounding space
              char* end = nullptr;
              const double f = strtod(num.c_str(), &end);
              if (isBooleanText(num) || num.empty() || (end && *end) || !std::isfinite(f)) {
                fprintf(stderr, "%s writes a number, so it cannot take \"%s\".\n",
                        annotationName.c_str(), value.c_str());
                exit(1);
              }
              auto fit = a.ann.floats.find(full);
              if (fit == a.ann.floats.end()) {
                fit = a.ann.floats.emplace(full, vector<double>(n, fallback)).first;
              }
              floatCol = &fit->second;
              floatVal = f;
              valueParsed = true;
            }
            double* const dst = floatCol->data();
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = floatVal;
            }
            break;
          }
          case detail::Dtype::Other: {
            if (!valueParsed) {
              if (isBooleanText(value)) {
                fprintf(stderr, "%s writes a value, so it cannot take \"%s\".\n", full.c_str(),
                        value.c_str());
                exit(1);
              }
              auto sit = a.ann.strings.find(full);
              if (sit == a.ann.strings.end()) {
                sit = a.ann.strings.emplace(full, vector<string>(n, fallbackText)).first;
              }
              strCol = &sit->second;
              valueParsed = true;
            }
            vector<string>& dst = *strCol;
            for (size_t i = 0; i < n; ++i) {
              if (mp[i]) dst[i] = value;
            }
            break;
          }
        }
      }

      if (!groupedIndices.empty()) {
        auto idxIt = a.ann.ints.find("condition_index_1_residue");
        if (idxIt == a.ann.ints.end()) {
          idxIt = a.ann.ints.emplace("condition_index_1_residue", vector<int>(n, 1)).first;
        }
        int* const idxDst = idxIt->second.data();
        for (auto& [label, idxs] : groupedIndices) {
          for (const int idx : idxs) idxDst[idx] = 0;
          auto pit = pendingIdxMap.find(label);
          if (pit == pendingIdxMap.end()) {
            const size_t pos = pendingIndexGroups.size();
            pendingIdxMap.emplace(label, pos);
            pendingIndexGroups.push_back({std::move(label), std::move(idxs)});
          } else {
            auto& dst = pendingIndexGroups[pit->second].second;
            dst.insert(dst.end(), idxs.begin(), idxs.end());
          }
        }
      }
    }
  }

  // 🔴 A GROUP IS NUMBERED AFTER EVERY DEFAULT GROUP, AND AN EMPTY ONE TAKES NO NUMBER. The ids
  // start past the highest the default grouping produced, and a label whose atoms all turned
  // out to be indexed anyway is SKIPPED rather than given an id nothing carries - which would
  // shift every later group by one.
  if (!pendingIndexGroups.empty()) {
    vector<int> groupIds = atoms::defaultIndexGroups(a);
    const vector<int>& isIndexed = a.ann.ints["condition_index_1_residue"];
    // `sync_index_groups` (RFD4-Proteina conditions_reporting.py:309-329, preserve_manual_edits): two atoms share a
    // group iff they share both the default group and the current one - for every atom, a contig's new segment too,
    // which carries the group upstream's sentinel is given (contig.h; atomworks expandable_segment.py:70-88)
    if (const auto given = a.ann.ints.find("condition_index-group_1_token");
        given != a.ann.ints.end() && n > 0) {
      static_assert(sizeof(int) == 4, "packOrderedPair expects 32-bit int");
      const int* const giv = given->second.data();
      int* const gids = groupIds.data();
      vector<uint64_t> uniq;
      uint64_t prevK = detail::packOrderedPair(gids[0], giv[0]);
      uniq.push_back(prevK);
      for (size_t i = 1; i < n; ++i) {
        const uint64_t k = detail::packOrderedPair(gids[i], giv[i]);
        if (k != prevK) {
          uniq.push_back(k);
          prevK = k;
        }
      }
      std::sort(uniq.begin(), uniq.end());
      uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
      if (uniq.size() == 1) {
        std::fill(groupIds.begin(), groupIds.end(), 0);
      } else {
        detail::U64RankMap rankMap;
        const bool useHash = uniq.size() > 256 && rankMap.build(uniq);
        uint64_t lastK = detail::packOrderedPair(gids[0], giv[0]);
        int lastR = useHash
                        ? rankMap.lookup(lastK)
                        : static_cast<int>(std::lower_bound(uniq.begin(), uniq.end(), lastK) -
                                           uniq.begin());
        gids[0] = lastR;
        for (size_t i = 1; i < n; ++i) {
          const uint64_t k = detail::packOrderedPair(gids[i], giv[i]);
          if (k != lastK) {
            lastK = k;
            lastR = useHash
                        ? rankMap.lookup(k)
                        : static_cast<int>(std::lower_bound(uniq.begin(), uniq.end(), k) -
                                           uniq.begin());
          }
          gids[i] = lastR;
        }
      }
    }
    int nextId = -1;
    for (const int v : groupIds) nextId = std::max(nextId, v);
    ++nextId;
    int* const gids = groupIds.data();
    const int* const isIdxPtr = isIndexed.data();
    for (const auto& [label, idxs] : pendingIndexGroups) {
      (void)label;
      bool any = false;
      for (const int idx : idxs) {
        if (!isIdxPtr[idx]) {
          gids[idx] = nextId;
          any = true;
        }
      }
      if (any) ++nextId;
    }
    a.ann.ints["condition_index-group_1_token"] = std::move(groupIds);
  }

  if (swappedResId) a.site.resId = std::move(realResId);
  a.ids = cif::computeIds(a.site, a.bonds);
}

}  // namespace conditions
}  // namespace rfd4p
