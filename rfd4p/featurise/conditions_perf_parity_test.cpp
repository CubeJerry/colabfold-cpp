// Bit-exact parity (outputs + exact refusal messages) and 10-cycle paired ABBA benchmark
// for rfd4p/featurise/conditions.h.
//
// Debug (glibcxx debug + assertions):
//   g++ -O1 -std=c++20 -Wall -Wextra -Werror -D_USE_MATH_DEFINES -D_GLIBCXX_ASSERTIONS
//     -D_GLIBCXX_DEBUG -pthread -I. -Irfd4p/featurise
//     rfd4p/featurise/conditions_perf_parity_test.cpp -o conditions_perf_parity_debug
//
// Release (paired ABBA benchmark):
//   g++ -O2 -DNDEBUG -std=c++20 -Wall -Wextra -Werror -D_USE_MATH_DEFINES -ffp-contract=off
//     -pthread -I. -Irfd4p/featurise
//     rfd4p/featurise/conditions_perf_parity_test.cpp -o conditions_perf_parity_release
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#endif
#include "selection.h"
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
#include "conditions.h"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <process.h>
#else
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

using std::string;
using std::vector;

uint64_t g_checks = 0;

void require(bool cond, const char* msg) {
  ++g_checks;
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    std::exit(1);
  }
}

void requireMsg(bool cond, const string& msg) {
  ++g_checks;
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    std::exit(1);
  }
}

// Verbatim pre-optimization origin/faster (4014fd17) implementation for bit-exact parity & ABBA.
namespace ref_cond {

using rfd4p::conditions::Arms;
using rfd4p::conditions::Entry;
using rfd4p::conditions::Spec;
using std::string;
using std::vector;

inline bool coerceBool(const string& v, const char* what) {
  string low = v;
  for (char& c : low) c = (char)tolower((unsigned char)c);
  if (low == "true") return true;
  if (low == "false") return false;
  fprintf(stderr, "%s: expected a boolean condition value (true/false), got '%s'\n", what,
          v.c_str());
  exit(1);
}

inline vector<int> defaultCoordinateGroups(const rfd4p::atoms::AtomArray& a) {
  const size_t n = a.n();
  vector<int> groups(n, -1);
  auto it = a.ann.floats.find("condition_coordinate_1_atom");
  if (it == a.ann.floats.end() || it->second.size() != n * 3) return groups;
  for (size_t i = 0; i < n; ++i) {
    if (std::isfinite(it->second[i * 3]) && std::isfinite(it->second[i * 3 + 1]) &&
        std::isfinite(it->second[i * 3 + 2])) {
      groups[i] = 0;
    }
  }
  return groups;
}

inline void assertCoordinateGroups(rfd4p::atoms::AtomArray& a, const vector<int>& groups,
                                   const vector<int>& old) {
  const size_t n = a.n();
  auto refuse = [](const char* why) {
    fprintf(stderr, "%s\n", why);
    exit(1);
  };
  auto it = a.ann.floats.find("condition_coordinate_1_atom");
  const vector<double>* absolute =
      it != a.ann.floats.end() && it->second.size() == n * 3 ? &it->second : nullptr;
  auto finite3 = [](const double* v) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
  };
  auto unset3 = [](const double* v) {
    return std::isnan(v[0]) && std::isnan(v[1]) && std::isnan(v[2]);
  };
  for (size_t i = 0; i < n; ++i) {
    if (absolute && !finite3(&(*absolute)[i * 3]) && !unset3(&(*absolute)[i * 3])) {
      refuse("Absolute coordinate targets must be entirely finite or entirely unset (NaN) per atom.");
    }
  }
  for (size_t i = 0; i < n; ++i) {
    if ((absolute && finite3(&(*absolute)[i * 3])) != (groups[i] == 0)) {
      refuse("Coordinate group 0 must match absolute coordinate conditioning; modify C_CRD first.");
    }
  }
  auto pit = a.ann.floats.find("condition_InternalCoordinate_1_atom");
  if (pit == a.ann.floats.end() || pit->second.size() != n * 3) return;
  vector<uint8_t> preserved(n, 0);
  std::set<int> ids;
  for (const int g : groups) if (g > 0) ids.insert(g);
  for (const int gid : ids) {
    std::set<int> previous;
    for (size_t i = 0; i < n; ++i) if (groups[i] == gid) previous.insert(old[i]);
    if (previous.size() != 1 || *previous.begin() <= 0) continue;
    const int p = *previous.begin();
    bool same = true;
    for (size_t i = 0; i < n && same; ++i) same = (groups[i] == gid) == (old[i] == p);
    if (same) for (size_t i = 0; i < n; ++i) if (groups[i] == gid) preserved[i] = 1;
  }
  for (size_t i = 0; i < n; ++i) {
    if (!preserved[i]) for (int c = 0; c < 3; ++c) pit->second[i * 3 + c] = NAN;
  }
}

inline void separateCoordinateGroups(vector<rfd4p::atoms::AtomArray>& arrays) {
  int next = 1;
  for (rfd4p::atoms::AtomArray& a : arrays) {
    const size_t n = a.n();
    auto have = a.ann.ints.find("condition_CoordinateGroup_1_atom");
    const vector<int> old = have != a.ann.ints.end() ? have->second : defaultCoordinateGroups(a);
    vector<int> groups = old;
    auto intcrd = a.ann.floats.find("condition_InternalCoordinate_1_atom");
    if (intcrd != a.ann.floats.end() && intcrd->second.size() == n * 3) {
      for (size_t i = 0; i < n; ++i) {
        if (old[i] > 0) continue;
        for (int c = 0; c < 3; ++c) {
          if (std::isfinite(intcrd->second[i * 3 + c])) {
            fprintf(stderr, "Internal coordinate targets exist outside internal coordinate groups.\n");
            exit(1);
          }
        }
      }
    }
    std::set<int> ids;
    for (const int g : old) if (g > 0) ids.insert(g);
    for (const int gid : ids) {
      for (size_t i = 0; i < n; ++i) if (old[i] == gid) groups[i] = next;
      ++next;
    }
    if (have != a.ann.ints.end()) have->second = groups;
  }
}

inline string normalizeCatLabel(const string& value) {
  string label = value;
  vector<string> parts;
  {
    size_t at = 0;
    while (true) {
      const size_t dot = label.find('.', at);
      parts.push_back(label.substr(at, dot == string::npos ? string::npos : dot - at));
      if (dot == string::npos) break;
      at = dot + 1;
    }
  }
  if (parts.size() == 4 && parts[3] == "x") {
    label = label.substr(0, label.size() - 2);
    parts.pop_back();
  }
  const bool valid =
      label == "x.x.x" ||
      (parts.size() == 3 && parts[1] == "x" && parts[2] == "x" && rfd4p::tables::CATH_C.count(parts[0])) ||
      (parts.size() == 3 && parts[2] == "x" && rfd4p::tables::CATH_A.count(parts[0] + "." + parts[1])) ||
      (parts.size() == 3 && rfd4p::tables::CATH_T.count(label));
  if (!valid) {
    fprintf(stderr, "Unknown CAT label '%s'; choose a C/A/T label from the model vocabulary, or "
                    "'x.x.x' to clear.\n", value.c_str());
    exit(1);
  }
  return label + ".x";
}

inline bool isBooleanText(const string& v) {
  string low = v;
  for (char& c : low) c = (char)tolower((unsigned char)c);
  return low == "true" || low == "false";
}

inline void applyConditions(rfd4p::atoms::AtomArray& a, const Spec& conditions,
                            const vector<int>& originalResId) {
  const size_t n = a.n();
  for (const auto& [annotationName, values] : conditions) {
    auto it = rfd4p::tables::CONDITION_REGISTRY.find(annotationName);
    if (it == rfd4p::tables::CONDITION_REGISTRY.end()) continue;
    const string dtype = it->second.dtype;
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
          for (char c : value) digits = digits && isdigit((unsigned char)c);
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
  const vector<int> realResId = a.site.resId;
  if (originalResId.size() == n) a.site.resId = originalResId;
  vector<std::pair<string, vector<int>>> pendingIndexGroups;

  for (const auto& [annotationName, values] : conditions) {
    string full, dtype;
    double resolvedDefault = 0;
    try {
      const rfd4p::selection::query::Resolved r = rfd4p::selection::query::resolve(annotationName);
      full = r.fullName;
      dtype = r.dtype;
      if (r.def.t == rfd4p::selection::query::Q::NUM) resolvedDefault = r.def.d;
    } catch (const std::exception&) {
      fprintf(stderr, "condition '%s' is not in the registry\n", annotationName.c_str());
      exit(1);
    }
    const auto specIt = rfd4p::tables::CONDITION_REGISTRY.find(annotationName);
    const string enumName =
        specIt == rfd4p::tables::CONDITION_REGISTRY.end() ? "" : specIt->second.enumName;
    auto annSpec = rfd4p::tables::ANNOTATIONS_1BODY.find(full);
    const double fallback =
        annSpec == rfd4p::tables::ANNOTATIONS_1BODY.end() ? resolvedDefault : annSpec->second.fallback;
    const string fallbackText =
        annSpec == rfd4p::tables::ANNOTATIONS_1BODY.end() ? string() : string(annSpec->second.text);

    if (dtype == "crdgrp") {
      if (!a.ann.ints.count(full)) a.ann.ints[full] = defaultCoordinateGroups(a);
      vector<int> groups = a.ann.ints[full];
      const vector<int> defaults = defaultCoordinateGroups(a);
      for (const auto& [value, entries] : values) {
        for (const Entry& e : entries) {
          const vector<uint8_t> mask = rfd4p::selection::evalSelection(a, e.select);
          for (size_t i = 0; i < n; ++i) {
            if (!mask[i]) continue;
            groups[i] = (value.empty() || value == "null") ? defaults[i] : atoi(value.c_str());
          }
        }
      }
      assertCoordinateGroups(a, groups, a.ann.ints[full]);
      a.ann.ints[full] = groups;
      continue;
    }

    for (const auto& [value, entries] : values) {
      vector<std::pair<string, vector<int>>> groupedIndices;
      for (const Entry& e : entries) {
        const vector<uint8_t> mask = rfd4p::selection::evalSelection(a, e.select);
        vector<int> indices;
        for (size_t i = 0; i < n; ++i) if (mask[i]) indices.push_back((int)i);

        const bool unindexedGroup =
            full == "condition_index_1_residue" && !coerceBool(value, annotationName.c_str());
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
          auto at = std::find_if(groupedIndices.begin(), groupedIndices.end(),
                                 [&](const auto& kv) { return kv.first == e.group; });
          if (at == groupedIndices.end()) {
            groupedIndices.push_back({e.group, {}});
            at = groupedIndices.end() - 1;
          }
          at->second.insert(at->second.end(), indices.begin(), indices.end());
          continue;
        }
        if (dtype == "coord") {
          const bool active = coerceBool(value, annotationName.c_str());
          if (!a.ann.floats.count(full)) a.ann.floats[full].assign(n * 3, NAN);
          vector<double>& crd = a.ann.floats[full];
          for (const int idx : indices) {
            crd[idx * 3] = active ? a.site.x[idx] : NAN;
            crd[idx * 3 + 1] = active ? a.site.y[idx] : NAN;
            crd[idx * 3 + 2] = active ? a.site.z[idx] : NAN;
          }
          vector<int> crdGrp = a.ann.ints.count("condition_CoordinateGroup_1_atom")
                                   ? a.ann.ints["condition_CoordinateGroup_1_atom"]
                                   : defaultCoordinateGroups(a);
          const vector<int> defGrp = defaultCoordinateGroups(a);
          const vector<int> before = crdGrp;
          for (const int idx : indices) {
            if (active || crdGrp[idx] <= 0) crdGrp[idx] = defGrp[idx];
          }
          assertCoordinateGroups(a, crdGrp, before);
          a.ann.ints["condition_CoordinateGroup_1_atom"] = crdGrp;
        } else if (dtype == "seq") {
          if (!a.ann.strings.count(full)) a.ann.strings[full].assign(n, "<M>");
          vector<string>& seq = a.ann.strings[full];
          const bool on = coerceBool(value, annotationName.c_str());
          for (const int idx : indices) seq[idx] = on ? a.site.resName[idx] : string("<M>");
        } else if (dtype == "bool") {
          if (!a.ann.ints.count(full)) a.ann.ints[full].assign(n, (int)fallback);
          const bool b = coerceBool(value, annotationName.c_str());
          for (const int idx : indices) a.ann.ints[full][idx] = b ? 1 : 0;
        } else if (dtype == "enum") {
          if (!a.ann.ints.count(full)) a.ann.ints[full].assign(n, (int)fallback);
          int enumVal = 0;
          const size_t start = (!value.empty() && value[0] == '-') ? 1u : 0u;
          bool numeric = start < value.size();
          for (size_t k = start; k < value.size(); ++k) {
            if (!isdigit((unsigned char)value[k])) { numeric = false; break; }
          }
          if (numeric) {
            auto [ptr, ec] = std::from_chars(value.data(), value.data() + value.size(), enumVal);
            if (ec != std::errc{} || ptr != value.data() + value.size()) {
              fprintf(stderr, "Invalid enum value %s for %s\n", value.c_str(),
                      annotationName.c_str());
              exit(1);
            }
            auto members = rfd4p::tables::CONDITION_ENUMS.find(enumName);
            bool member = false;
            if (members != rfd4p::tables::CONDITION_ENUMS.end()) {
              for (const auto& [name, v] : members->second) member = member || v == enumVal;
            }
            if (!member) {
              fprintf(stderr, "Invalid enum value %s for %s\n", value.c_str(),
                      annotationName.c_str());
              exit(1);
            }
          } else {
            auto members = rfd4p::tables::CONDITION_ENUMS.find(enumName);
            if (members == rfd4p::tables::CONDITION_ENUMS.end()) {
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
          for (const int idx : indices) a.ann.ints[full][idx] = enumVal;
        } else if (dtype == "centroid") {
          if (!a.ann.floats.count(full)) a.ann.floats[full].assign(n * 3, NAN);
          vector<double> parts;
          bool ok = true;
          for (const string& p : rfd4p::selection::splitTopLevel(value, ',')) {
            const string t = rfd4p::selection::trim(p);
            char* end = nullptr;
            const double v = strtod(t.c_str(), &end);
            if (t.empty() || !end || *end != '\0' || !std::isfinite(v)) ok = false;
            parts.push_back(v);
          }
          if (parts.size() != 3 || !ok) {
            fprintf(stderr, "ChainCentroid value must have exactly 3 components (x, y, z), got "
                            "'%s'.\n", value.c_str());
            exit(1);
          }
          for (const int idx : indices) {
            for (int k = 0; k < 3; ++k) a.ann.floats[full][idx * 3 + k] = parts[k];
          }
        } else if (dtype == "cath") {
          if (!a.ann.strings.count(full)) a.ann.strings[full].assign(n, "x.x.x.x");
          const string cath = normalizeCatLabel(value);
          for (const int idx : indices) a.ann.strings[full][idx] = cath;
        } else if (dtype == "int") {
          int group = 0;
          const auto [ptr, ec] = std::from_chars(value.data(), value.data() + value.size(), group);
          if (ec != std::errc{} || ptr != value.data() + value.size() ||
              std::to_string(group) != value) {
            fprintf(stderr, "%s takes a group number, not \"%s\".\n", annotationName.c_str(),
                    value.c_str());
            exit(1);
          }
          if (!a.ann.ints.count(full)) a.ann.ints[full] = rfd4p::atoms::defaultIndexGroups(a);
          for (const int idx : indices) a.ann.ints[full][idx] = group;
        } else if (dtype == "float") {
          const string num = rfd4p::selection::trim(value);
          char* end = nullptr;
          const double f = strtod(num.c_str(), &end);
          if (isBooleanText(num) || num.empty() || (end && *end) || !std::isfinite(f)) {
            fprintf(stderr, "%s writes a number, so it cannot take \"%s\".\n",
                    annotationName.c_str(), value.c_str());
            exit(1);
          }
          if (!a.ann.floats.count(full)) a.ann.floats[full].assign(n, fallback);
          for (const int idx : indices) a.ann.floats[full][idx] = f;
        } else {
          if (isBooleanText(value)) {
            fprintf(stderr, "%s writes a value, so it cannot take \"%s\".\n", full.c_str(),
                    value.c_str());
            exit(1);
          }
          if (!a.ann.strings.count(full)) a.ann.strings[full].assign(n, fallbackText);
          for (const int idx : indices) a.ann.strings[full][idx] = value;
        }
      }

      if (!groupedIndices.empty()) {
        if (!a.ann.ints.count("condition_index_1_residue")) {
          a.ann.ints["condition_index_1_residue"].assign(n, 1);
        }
        for (const auto& [label, idxs] : groupedIndices) {
          for (const int idx : idxs) a.ann.ints["condition_index_1_residue"][idx] = 0;
          auto at = std::find_if(pendingIndexGroups.begin(), pendingIndexGroups.end(),
                                 [&, &label = label](const auto& kv) { return kv.first == label; });
          if (at == pendingIndexGroups.end()) {
            pendingIndexGroups.push_back({label, {}});
            at = pendingIndexGroups.end() - 1;
          }
          at->second.insert(at->second.end(), idxs.begin(), idxs.end());
        }
      }
    }
  }

  if (!pendingIndexGroups.empty()) {
    vector<int> groupIds = rfd4p::atoms::defaultIndexGroups(a);
    const vector<int>& isIndexed = a.ann.ints["condition_index_1_residue"];
    if (const auto given = a.ann.ints.find("condition_index-group_1_token");
        given != a.ann.ints.end()) {
      auto key = [&](size_t i) { return std::make_pair(groupIds[i], given->second[i]); };
      std::map<std::pair<int, int>, int> rank;
      for (size_t i = 0; i < n; ++i) rank[key(i)] = 0;
      int count = 0;
      for (auto& entry : rank) entry.second = count++;
      for (size_t i = 0; i < n; ++i) groupIds[i] = rank[key(i)];
    }
    int nextId = -1;
    for (const int v : groupIds) nextId = std::max(nextId, v);
    ++nextId;
    for (const auto& [label, idxs] : pendingIndexGroups) {
      vector<int> unindexed;
      for (const int idx : idxs) if (!isIndexed[idx]) unindexed.push_back(idx);
      if (unindexed.empty()) continue;
      for (const int idx : unindexed) groupIds[idx] = nextId;
      ++nextId;
    }
    a.ann.ints["condition_index-group_1_token"] = groupIds;
  }

  a.site.resId = realResId;
  a.ids = rfd4p::cif::computeIds(a.site, a.bonds);
}

}  // namespace ref_cond

// Deterministic PRNG for reproducible fuzzing & workloads.
struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed) {}
  uint64_t nextU64() {
    s += 0x9e3779b97f4a7c15ULL;
    uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  int range(int lo, int hi) {
    const uint64_t span = static_cast<uint64_t>(static_cast<int64_t>(hi) - lo + 1);
    return static_cast<int>(static_cast<int64_t>(lo) + static_cast<int64_t>(nextU64() % span));
  }
};

uint64_t doubleBits(double d) {
  uint64_t u = 0;
  std::memcpy(&u, &d, sizeof(u));
  return u;
}

bool doubleVecBitExact(const vector<double>& a, const vector<double>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (std::isnan(a[i]) && std::isnan(b[i])) continue;
    if (doubleBits(a[i]) != doubleBits(b[i])) return false;
  }
  return true;
}

void assertAtomArrayBitExact(const rfd4p::atoms::AtomArray& ref,
                             const rfd4p::atoms::AtomArray& opt,
                             const char* label) {
  requireMsg(ref.n() == opt.n(), string(label) + ": n mismatch");
  requireMsg(ref.site.resId == opt.site.resId, string(label) + ": site.resId mismatch");
  requireMsg(ref.ids.chainIid == opt.ids.chainIid, string(label) + ": ids.chainIid mismatch");
  requireMsg(ref.ids.pnUnitId == opt.ids.pnUnitId, string(label) + ": ids.pnUnitId mismatch");
  requireMsg(ref.ids.pnUnitIid == opt.ids.pnUnitIid, string(label) + ": ids.pnUnitIid mismatch");
  requireMsg(ref.ids.moleculeId == opt.ids.moleculeId, string(label) + ": ids.moleculeId mismatch");
  requireMsg(ref.ids.moleculeIid == opt.ids.moleculeIid, string(label) + ": ids.moleculeIid mismatch");
  requireMsg(ref.ids.chainEntity == opt.ids.chainEntity, string(label) + ": ids.chainEntity mismatch");
  requireMsg(ref.ids.pnUnitEntity == opt.ids.pnUnitEntity, string(label) + ": ids.pnUnitEntity mismatch");
  requireMsg(ref.ids.moleculeEntity == opt.ids.moleculeEntity,
             string(label) + ": ids.moleculeEntity mismatch");

  requireMsg(ref.ann.ints == opt.ann.ints, string(label) + ": ann.ints mismatch");
  requireMsg(ref.ann.strings == opt.ann.strings, string(label) + ": ann.strings mismatch");
  requireMsg(ref.ann.floats.size() == opt.ann.floats.size(),
             string(label) + ": ann.floats key count mismatch");
  for (const auto& [k, rv] : ref.ann.floats) {
    auto it = opt.ann.floats.find(k);
    requireMsg(it != opt.ann.floats.end(), string(label) + ": missing float ann " + k);
    requireMsg(doubleVecBitExact(rv, it->second),
               string(label) + ": float ann bit mismatch on " + k);
  }
}

rfd4p::atoms::AtomArray makeProteinAtoms(size_t nAtoms, int nChains = 4, int atomsPerRes = 4) {
  static const char* kResNames[8] = {"ALA", "GLY", "SER", "VAL", "LEU", "ASP", "LYS", "PHE"};
  static const char* kAtomNames[4] = {"N", "CA", "C", "O"};
  static const char* kElems[4] = {"N", "C", "C", "O"};
  static const int kZ[4] = {7, 6, 6, 8};

  rfd4p::atoms::AtomArray a;
  a.site.n = nAtoms;
  a.site.atomName.resize(nAtoms);
  a.site.element.resize(nAtoms);
  a.site.atomicNumber.resize(nAtoms);
  a.site.resName.resize(nAtoms);
  a.site.chainId.resize(nAtoms);
  a.site.insCode.assign(nAtoms, "");
  a.site.labelAltId.assign(nAtoms, "");
  a.site.chemCompType.assign(nAtoms, "L-PEPTIDE LINKING");
  a.site.resId.resize(nAtoms);
  a.site.authSeqId.resize(nAtoms);
  a.site.atomId.resize(nAtoms);
  a.site.labelEntityId.resize(nAtoms);
  a.site.charge.assign(nAtoms, 0);
  a.site.hetero.assign(nAtoms, 0);
  a.site.isPolymer.assign(nAtoms, 1);
  a.site.isAromatic.assign(nAtoms, 0);
  a.site.isLeavingAtom.assign(nAtoms, 0);
  a.site.chainType.assign(nAtoms, rfd4p::tables::CT_POLYPEPTIDE_L);
  a.site.x.resize(nAtoms);
  a.site.y.resize(nAtoms);
  a.site.z.resize(nAtoms);
  a.site.bFactor.assign(nAtoms, 20.0);
  a.site.occupancy.assign(nAtoms, 1.0);
  a.tokenId.resize(nAtoms);

  const size_t perChain = std::max<size_t>(1, (nAtoms + static_cast<size_t>(nChains) - 1) /
                                                  static_cast<size_t>(nChains));
  for (size_t i = 0; i < nAtoms; ++i) {
    const int ch = std::min(nChains - 1, static_cast<int>(i / perChain));
    const size_t local = i - static_cast<size_t>(ch) * perChain;
    const int res = static_cast<int>(local / static_cast<size_t>(atomsPerRes)) + 1;
    const int ai = static_cast<int>(i % static_cast<size_t>(atomsPerRes));
    a.site.chainId[i] = string(1, static_cast<char>('A' + (ch % 26)));
    a.site.labelEntityId[i] = ch + 1;
    a.site.resId[i] = res;
    a.site.authSeqId[i] = res;
    a.site.atomId[i] = static_cast<int>(i) + 1;
    a.site.resName[i] = kResNames[(res + ch) % 8];
    a.site.atomName[i] = kAtomNames[ai % 4];
    a.site.element[i] = kElems[ai % 4];
    a.site.atomicNumber[i] = kZ[ai % 4];
    a.site.x[i] = static_cast<double>(i) * 0.125 - 10.0;
    a.site.y[i] = static_cast<double>(res) * 0.5;
    a.site.z[i] = static_cast<double>(ch) * 3.25 + static_cast<double>(ai);
    a.tokenId[i] = static_cast<int>(i / static_cast<size_t>(atomsPerRes));
  }
  a.ids = rfd4p::cif::computeIds(a.site, a.bonds);
  return a;
}

// ------------------------------------------------------------ Refusal subprocess oracle
enum RefusalCase {
  RC_COERCE_BAD = 0,
  RC_COERCE_NUL,
  RC_ASSERT_MIXED_NAN,
  RC_ASSERT_INF,
  RC_ASSERT_GRP0_MISMATCH_ABS,
  RC_ASSERT_GRP0_MISMATCH_NOABS,
  RC_ASSERT_PRECEDENCE_MSG1_OVER_MSG2,
  RC_SEP_FINITE_OUTSIDE_NOANN,
  RC_SEP_FINITE_OUTSIDE_WITHANN,
  RC_CATH_EMPTY,
  RC_CATH_BAD_C,
  RC_CATH_4PART_NONX,
  RC_CATH_5PART,
  RC_CATH_NUL,
  RC_APPLY_INTCRD,
  RC_APPLY_TWOBODY,
  RC_APPLY_INTERNAL,
  RC_APPLY_CRDGRP_ZERO,
  RC_APPLY_CRDGRP_OVER32767,
  RC_APPLY_CRDGRP_9DIGITS,
  RC_APPLY_CRDGRP_NUL,
  RC_APPLY_CRDGRP_EXTRA_KEYS,
  RC_APPLY_CRDGRP_EMPTY_SELECT,
  RC_APPLY_UNKNOWN_COND,
  RC_APPLY_GROUP_ON_HOT,
  RC_APPLY_GROUP_ON_IDX_TRUE,
  RC_APPLY_MISSING_GROUP_IDX_FALSE,
  RC_APPLY_ENUM_DASH,
  RC_APPLY_ENUM_OVERFLOW,
  RC_APPLY_ENUM_BAD_NAME,
  RC_APPLY_CENTROID_2PARTS,
  RC_APPLY_CENTROID_4PARTS,
  RC_APPLY_CENTROID_NAN,
  RC_APPLY_CENTROID_INF,
  RC_APPLY_CENTROID_TRAIL,
  RC_APPLY_IDXGRP_LEADING_ZERO,
  RC_APPLY_IDXGRP_NEG_ZERO,
  RC_APPLY_IDXGRP_OVERFLOW,
  RC_APPLY_FLOAT_BOOL,
  RC_APPLY_FLOAT_NAN,
  RC_APPLY_FLOAT_INF,
  RC_APPLY_FLOAT_EMPTY,
  RC_APPLY_STR_BOOL,
  RC_COUNT
};

template <bool UseRef>
void runRefusalCase(int id) {
  auto make2 = [] { return makeProteinAtoms(2, 1, 1); };
  rfd4p::conditions::Entry selA{"sel('A')", "", false, 1};
  auto runApply = [&](rfd4p::atoms::AtomArray& a, const rfd4p::conditions::Spec& s) {
    if constexpr (UseRef) ref_cond::applyConditions(a, s, a.site.resId);
    else rfd4p::conditions::applyConditions(a, s, a.site.resId);
  };
  auto runAssert = [&](rfd4p::atoms::AtomArray& a, const vector<int>& g, const vector<int>& o) {
    if constexpr (UseRef) ref_cond::assertCoordinateGroups(a, g, o);
    else rfd4p::conditions::assertCoordinateGroups(a, g, o);
  };
  auto runSep = [&](vector<rfd4p::atoms::AtomArray>& arr) {
    if constexpr (UseRef) ref_cond::separateCoordinateGroups(arr);
    else rfd4p::conditions::separateCoordinateGroups(arr);
  };

  switch (id) {
    case RC_COERCE_BAD:
      if constexpr (UseRef) (void)ref_cond::coerceBool("maybe", "C_HOT");
      else (void)rfd4p::conditions::coerceBool("maybe", "C_HOT");
      break;
    case RC_COERCE_NUL: {
      string s("true", 4);
      s.push_back('\0');
      if constexpr (UseRef) (void)ref_cond::coerceBool(s, "C_HOT");
      else (void)rfd4p::conditions::coerceBool(s, "C_HOT");
      break;
    }
    case RC_ASSERT_MIXED_NAN: {
      auto a = make2();
      a.ann.floats["condition_coordinate_1_atom"] = {1.0, NAN, 3.0, NAN, NAN, NAN};
      runAssert(a, {-1, -1}, {-1, -1});
      break;
    }
    case RC_ASSERT_INF: {
      auto a = make2();
      a.ann.floats["condition_coordinate_1_atom"] = {
          std::numeric_limits<double>::infinity(), 2.0, 3.0, NAN, NAN, NAN};
      runAssert(a, {-1, -1}, {-1, -1});
      break;
    }
    case RC_ASSERT_GRP0_MISMATCH_ABS: {
      auto a = make2();
      a.ann.floats["condition_coordinate_1_atom"] = {1.0, 2.0, 3.0, NAN, NAN, NAN};
      runAssert(a, {1, -1}, {1, -1});
      break;
    }
    case RC_ASSERT_GRP0_MISMATCH_NOABS: {
      auto a = make2();
      runAssert(a, {0, -1}, {0, -1});
      break;
    }
    case RC_ASSERT_PRECEDENCE_MSG1_OVER_MSG2: {
      auto a = make2();
      // Atom 0 fails group-0 check, atom 1 fails mixed finite/NaN check: msg 1 MUST win.
      a.ann.floats["condition_coordinate_1_atom"] = {1.0, 2.0, 3.0, 4.0, NAN, 6.0};
      runAssert(a, {-1, -1}, {-1, -1});
      break;
    }
    case RC_SEP_FINITE_OUTSIDE_NOANN: {
      vector<rfd4p::atoms::AtomArray> arr = {make2()};
      arr[0].ann.floats["condition_InternalCoordinate_1_atom"] = {NAN, 0.0, NAN, NAN, NAN, NAN};
      runSep(arr);
      break;
    }
    case RC_SEP_FINITE_OUTSIDE_WITHANN: {
      vector<rfd4p::atoms::AtomArray> arr = {make2()};
      arr[0].ann.ints["condition_CoordinateGroup_1_atom"] = {1, 0};
      arr[0].ann.floats["condition_InternalCoordinate_1_atom"] = {1.0, 2.0, 3.0, NAN, NAN, 0.0};
      runSep(arr);
      break;
    }
    case RC_CATH_EMPTY:
      if constexpr (UseRef) (void)ref_cond::normalizeCatLabel("");
      else (void)rfd4p::conditions::normalizeCatLabel("");
      break;
    case RC_CATH_BAD_C:
      if constexpr (UseRef) (void)ref_cond::normalizeCatLabel("9.x.x");
      else (void)rfd4p::conditions::normalizeCatLabel("9.x.x");
      break;
    case RC_CATH_4PART_NONX:
      if constexpr (UseRef) (void)ref_cond::normalizeCatLabel("3.40.50.20");
      else (void)rfd4p::conditions::normalizeCatLabel("3.40.50.20");
      break;
    case RC_CATH_5PART:
      if constexpr (UseRef) (void)ref_cond::normalizeCatLabel("3.40.50.x.x");
      else (void)rfd4p::conditions::normalizeCatLabel("3.40.50.x.x");
      break;
    case RC_CATH_NUL: {
      string s = "3.40.50";
      s.push_back('\0');
      s += ".x";
      if constexpr (UseRef) (void)ref_cond::normalizeCatLabel(s);
      else (void)rfd4p::conditions::normalizeCatLabel(s);
      break;
    }
    case RC_APPLY_INTCRD: {
      auto a = make2();
      runApply(a, {{"C_INTCRD", {{"1", {selA}}}}});
      break;
    }
    case RC_APPLY_TWOBODY: {
      auto a = make2();
      runApply(a, {{"C_BP", {{"PAIR", {selA}}}}});
      break;
    }
    case RC_APPLY_INTERNAL: {
      auto a = make2();
      runApply(a, {{"SA_CRDSRC", {{"foo", {selA}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_ZERO: {
      auto a = make2();
      runApply(a, {{"C_CRDGRP", {{"0", {selA}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_OVER32767: {
      auto a = make2();
      runApply(a, {{"C_CRDGRP", {{"32768", {selA}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_9DIGITS: {
      auto a = make2();
      runApply(a, {{"C_CRDGRP", {{"000000001", {selA}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_NUL: {
      auto a = make2();
      string v = "1";
      v.push_back('\0');
      v += "2";
      runApply(a, {{"C_CRDGRP", {{v, {selA}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_EXTRA_KEYS: {
      auto a = make2();
      rfd4p::conditions::Entry bad{"sel('A')", "", false, 2};
      runApply(a, {{"C_CRDGRP", {{"1", {bad}}}}});
      break;
    }
    case RC_APPLY_CRDGRP_EMPTY_SELECT: {
      auto a = make2();
      rfd4p::conditions::Entry bad{"", "", false, 1};
      runApply(a, {{"C_CRDGRP", {{"1", {bad}}}}});
      break;
    }
    case RC_APPLY_UNKNOWN_COND: {
      auto a = make2();
      runApply(a, {{"C_NOT_REAL", {{"true", {selA}}}}});
      break;
    }
    case RC_APPLY_GROUP_ON_HOT: {
      auto a = make2();
      rfd4p::conditions::Entry g{"sel('A')", "g1", true, 2};
      runApply(a, {{"C_HOT", {{"true", {g}}}}});
      break;
    }
    case RC_APPLY_GROUP_ON_IDX_TRUE: {
      auto a = make2();
      rfd4p::conditions::Entry g{"sel('A')", "g1", true, 2};
      runApply(a, {{"C_IDX", {{"true", {g}}}}});
      break;
    }
    case RC_APPLY_MISSING_GROUP_IDX_FALSE: {
      auto a = make2();
      runApply(a, {{"C_IDX", {{"false", {selA}}}}});
      break;
    }
    case RC_APPLY_ENUM_DASH: {
      auto a = make2();
      runApply(a, {{"C_RAS", {{"-", {selA}}}}});
      break;
    }
    case RC_APPLY_ENUM_OVERFLOW: {
      auto a = make2();
      runApply(a, {{"C_RAS", {{"4294967296", {selA}}}}});
      break;
    }
    case RC_APPLY_ENUM_BAD_NAME: {
      auto a = make2();
      runApply(a, {{"C_SEC", {{"NOT_A_STATE", {selA}}}}});
      break;
    }
    case RC_APPLY_CENTROID_2PARTS: {
      auto a = make2();
      runApply(a, {{"C_CENTROID", {{"1.0, 2.0", {selA}}}}});
      break;
    }
    case RC_APPLY_CENTROID_4PARTS: {
      auto a = make2();
      runApply(a, {{"C_CENTROID", {{"1.0, 2.0, 3.0, 4.0", {selA}}}}});
      break;
    }
    case RC_APPLY_CENTROID_NAN: {
      auto a = make2();
      runApply(a, {{"C_CENTROID", {{"1.0, nan, 3.0", {selA}}}}});
      break;
    }
    case RC_APPLY_CENTROID_INF: {
      auto a = make2();
      runApply(a, {{"C_CENTROID", {{"1.0, inf, 3.0", {selA}}}}});
      break;
    }
    case RC_APPLY_CENTROID_TRAIL: {
      auto a = make2();
      runApply(a, {{"C_CENTROID", {{"1.0, 2.0xyz, 3.0", {selA}}}}});
      break;
    }
    case RC_APPLY_IDXGRP_LEADING_ZERO: {
      auto a = make2();
      runApply(a, {{"C_IDXGRP", {{"01", {selA}}}}});
      break;
    }
    case RC_APPLY_IDXGRP_NEG_ZERO: {
      auto a = make2();
      runApply(a, {{"C_IDXGRP", {{"-0", {selA}}}}});
      break;
    }
    case RC_APPLY_IDXGRP_OVERFLOW: {
      auto a = make2();
      runApply(a, {{"C_IDXGRP", {{"2147483648", {selA}}}}});
      break;
    }
    case RC_APPLY_FLOAT_BOOL: {
      auto a = make2();
      runApply(a, {{"C_SEQ_PROB_ALA", {{"true", {selA}}}}});
      break;
    }
    case RC_APPLY_FLOAT_NAN: {
      auto a = make2();
      runApply(a, {{"C_SEQ_PROB_ALA", {{"NaN", {selA}}}}});
      break;
    }
    case RC_APPLY_FLOAT_INF: {
      auto a = make2();
      runApply(a, {{"C_SEQ_PROB_ALA", {{"inf", {selA}}}}});
      break;
    }
    case RC_APPLY_FLOAT_EMPTY: {
      auto a = make2();
      runApply(a, {{"C_SEQ_PROB_ALA", {{"   ", {selA}}}}});
      break;
    }
    case RC_APPLY_STR_BOOL: {
      auto a = make2();
      runApply(a, {{"SA_SRC", {{"FALSE", {selA}}}}});
      break;
    }
    default:
      std::exit(99);
  }
}

struct ChildResult {
  int exitCode = 0;
  string stderrText;
};

ChildResult spawnRefusal(const char* argv0, const char* which, int caseId) {
  ChildResult res;
#ifdef _WIN32
  const string idStr = std::to_string(caseId);
  int pfd[2] = {-1, -1};
  require(_pipe(pfd, 4096, _O_BINARY) == 0, "_pipe failed");
  const int savedErr = _dup(2);
  require(savedErr >= 0, "_dup(2) failed");
  std::fflush(stderr);
  require(_dup2(pfd[1], 2) == 0, "_dup2 failed");
  _close(pfd[1]);

  const char* args[5] = {argv0, "__refuse_child", which, idStr.c_str(), nullptr};
  res.exitCode = static_cast<int>(_spawnv(_P_WAIT, argv0, args));

  std::fflush(stderr);
  _dup2(savedErr, 2);
  _close(savedErr);

  char buf[512];
  int nr = 0;
  while ((nr = _read(pfd[0], buf, sizeof(buf))) > 0) {
    res.stderrText.append(buf, static_cast<size_t>(nr));
  }
  _close(pfd[0]);
#else
  (void)argv0;
  std::fflush(stdout);
  std::fflush(stderr);
  int pfd[2] = {-1, -1};
  require(pipe(pfd) == 0, "pipe failed");
  const pid_t pid = fork();
  require(pid >= 0, "fork failed");
  if (pid == 0) {
    close(pfd[0]);
    dup2(pfd[1], 2);
    close(pfd[1]);
    if (std::strcmp(which, "ref") == 0) runRefusalCase<true>(caseId);
    else runRefusalCase<false>(caseId);
    _exit(0);
  }
  close(pfd[1]);
  char buf[512];
  ssize_t nr = 0;
  while ((nr = read(pfd[0], buf, sizeof(buf))) > 0) {
    res.stderrText.append(buf, static_cast<size_t>(nr));
  }
  close(pfd[0]);
  int status = 0;
  require(waitpid(pid, &status, 0) == pid, "waitpid failed");
  res.exitCode = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#endif
  return res;
}

// ------------------------------------------------------------ Unit & edge-case parity
void testUnitAndEdgeCases(const char* argv0) {
  // 1. coerceBool / isBooleanText
  {
    const vector<string> samples = {
        "true", "false", "TRUE", "FALSE", "TrUe", "FaLsE", "", " ", "true ", " false",
        "1", "0", "yes", "no", "tru", "fals", string("true\0", 5), string("fals\0", 5)};
    for (const string& s : samples) {
      require(rfd4p::conditions::isBooleanText(s) == ref_cond::isBooleanText(s),
              "isBooleanText parity");
      if (ref_cond::isBooleanText(s)) {
        require(rfd4p::conditions::coerceBool(s, "T") == ref_cond::coerceBool(s, "T"),
                "coerceBool parity");
      }
    }
  }

  // 2. defaultCoordinateGroups
  {
    for (size_t n : {size_t{0}, size_t{1}, size_t{7}}) {
      auto a = makeProteinAtoms(n, 1, 1);
      require(rfd4p::conditions::defaultCoordinateGroups(a) ==
                  ref_cond::defaultCoordinateGroups(a),
              "defaultCoordinateGroups absent");
      a.ann.floats["condition_coordinate_1_atom"] = {1.0};  // wrong length
      require(rfd4p::conditions::defaultCoordinateGroups(a) ==
                  ref_cond::defaultCoordinateGroups(a),
              "defaultCoordinateGroups wrong size");
      if (n > 0) {
        vector<double> crd(n * 3, NAN);
        crd[0] = -0.0;
        crd[1] = 0.0;
        crd[2] = 1.5;
        if (n >= 3) {
          crd[3] = 1.0;
          crd[4] = std::numeric_limits<double>::infinity();
          crd[5] = 2.0;
          crd[6] = 1.0;
          crd[7] = NAN;
          crd[8] = 2.0;
        }
        a.ann.floats["condition_coordinate_1_atom"] = crd;
        require(rfd4p::conditions::defaultCoordinateGroups(a) ==
                    ref_cond::defaultCoordinateGroups(a),
                "defaultCoordinateGroups mixed finite/NaN/Inf");
      }
    }
  }

  // 3. normalizeCatLabel
  {
    const vector<string> validLabels = {
        "x.x.x", "x.x.x.x", "1.x.x", "3.x.x.x", "6.x.x", "1.10.x",
        "3.40.x.x", "6.20.x", "1.10.10", "3.40.50", "3.40.50.x"};
    for (const string& lbl : validLabels) {
      require(rfd4p::conditions::normalizeCatLabel(lbl) == ref_cond::normalizeCatLabel(lbl),
              "normalizeCatLabel parity");
    }
  }

  // 4. assertCoordinateGroups edge cases (empty, 1-atom, aliased, swap, split, merge, INT_MAX/INT_MIN)
  {
    // Empty
    {
      auto r = makeProteinAtoms(0, 1, 1);
      r.ann.floats["condition_InternalCoordinate_1_atom"] = {};
      auto o = r;
      ref_cond::assertCoordinateGroups(r, {}, {});
      rfd4p::conditions::assertCoordinateGroups(o, {}, {});
      assertAtomArrayBitExact(r, o, "assert_empty");
    }
    // Single atom preserved with -0.0 & INF payload
    {
      auto r = makeProteinAtoms(1, 1, 1);
      r.ann.floats["condition_InternalCoordinate_1_atom"] = {
          -0.0, std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
      auto o = r;
      vector<int> g = {INT_MAX};
      ref_cond::assertCoordinateGroups(r, g, g);
      rfd4p::conditions::assertCoordinateGroups(o, g, g);
      assertAtomArrayBitExact(r, o, "assert_1atom_aliased_intmax");
    }
    // Sparse high IDs swap + split + merge + INT_MIN
    {
      auto r = makeProteinAtoms(10, 1, 1);
      r.ann.floats["condition_coordinate_1_atom"].assign(30, NAN);
      r.ann.floats["condition_coordinate_1_atom"][0] = 1.0;
      r.ann.floats["condition_coordinate_1_atom"][1] = 2.0;
      r.ann.floats["condition_coordinate_1_atom"][2] = 3.0;
      r.ann.floats["condition_InternalCoordinate_1_atom"].resize(30);
      for (size_t i = 0; i < 30; ++i) r.ann.floats["condition_InternalCoordinate_1_atom"][i] = (double)i + 0.5;
      auto o = r;
      // 0: abs(0), 1..2: swap 1000000 <-> INT_MAX (preserved), 3..4: split (lost),
      // 5..6: merged from two old groups (lost), 7: from INT_MIN (lost), 8..9: -1 (lost)
      vector<int> oldG = {0, 1000000, 1000000, INT_MAX, INT_MAX, 500000, 500001, INT_MIN, 700000, -1};
      vector<int> newG = {0, INT_MAX, INT_MAX, 1000000, 1000001, 500002, 500002, 800000, -1, INT_MIN};
      ref_cond::assertCoordinateGroups(r, newG, oldG);
      rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
      assertAtomArrayBitExact(r, o, "assert_sparse_mixed");
    }
  }

  // 5. separateCoordinateGroups edge cases (empty, missing ann with Inf intcrd, dense identity, sparse >256)
  {
    vector<rfd4p::atoms::AtomArray> refArr;
    refArr.push_back(makeProteinAtoms(0, 1, 1));
    {
      auto a = makeProteinAtoms(4, 1, 1);
      // No CoordinateGroup ann, Inf in InternalCoordinate (non-finite -> allowed!)
      a.ann.floats["condition_InternalCoordinate_1_atom"] = {
          NAN, NAN, NAN, std::numeric_limits<double>::infinity(), NAN, NAN,
          -std::numeric_limits<double>::infinity(), NAN, NAN, NAN, NAN, NAN};
      refArr.push_back(std::move(a));
    }
    {
      // Identity dense 1, 2
      auto a = makeProteinAtoms(4, 1, 1);
      a.ann.ints["condition_CoordinateGroup_1_atom"] = {1, 1, 2, -1};
      refArr.push_back(std::move(a));
    }
    {
      // Sparse > 256 unique positive IDs including INT_MAX and INT_MIN
      auto a = makeProteinAtoms(600, 2, 4);
      vector<int> g(600);
      for (size_t i = 0; i < 600; ++i) {
        if (i % 7 == 0) g[i] = -1;
        else if (i % 11 == 0) g[i] = INT_MIN;
        else if (i == 599) g[i] = INT_MAX;
        else g[i] = 100000 + static_cast<int>((i * 37) % 320);
      }
      a.ann.ints["condition_CoordinateGroup_1_atom"] = std::move(g);
      refArr.push_back(std::move(a));
    }
    auto optArr = refArr;
    ref_cond::separateCoordinateGroups(refArr);
    rfd4p::conditions::separateCoordinateGroups(optArr);
    require(refArr.size() == optArr.size(), "separate_edge size");
    for (size_t k = 0; k < refArr.size(); ++k) {
      assertAtomArrayBitExact(refArr[k], optArr[k], "separate_edge");
    }
  }

  // 6. applyConditions edge cases (aliased originalResId, wrong-size originalResId, empty entries arm,
  //    zero-match entry arm, all dtypes, C_IDX skipped empty group, sync_index_groups >256 + INT_MIN/INT_MAX)
  {
    auto base = makeProteinAtoms(40, 2, 4);
    rfd4p::conditions::Entry selA{"sel('A')", "", false, 1};
    rfd4p::conditions::Entry selB{"sel('B')", "", false, 1};
    rfd4p::conditions::Entry selNone{"res_id == 99999", "", false, 1};
    rfd4p::conditions::Entry selRes1{"sel('A/*/[1-2]/*')", "", false, 1};
    rfd4p::conditions::Entry selRes2{"sel('A/*/[2-3]/*')", "", false, 1};
    rfd4p::conditions::Entry grp1{"sel('A/*/[1]/*')", "g_cleared", true, 2};
    rfd4p::conditions::Entry grp2{"sel('A/*/[2-3]/*')", "g_kept", true, 2};
    rfd4p::conditions::Entry grp2b{"sel('A/*/[4]/*')", "g_kept", true, 2};
    rfd4p::conditions::Entry grp3{"sel('B/*/[1-2]/*')", "g_second", true, 2};

    rfd4p::conditions::Entry clearGrp1{"sel('A/*/[1]/*')", "", false, 1};
    rfd4p::conditions::Spec spec = {
        {"C_CRD", {{"true", {selA}}, {"false", {selRes1}}}},
        {"C_CRDGRP", {{"10", {selRes1}}, {"null", {selRes2}}}},
        {"C_SEQ", {{"TRUE", {selA}}, {"false", {selRes1}}}},
        {"C_HOT", {{"INVALID_NEVER_EVALUATED_BECAUSE_EMPTY", {}}, {"true", {selNone}}}},
        {"C_SEC", {{"HELIX", {selA}}, {"2", {selB}}}},
        {"C_CENTROID", {{"1.25, -0.0, 3.5", {selA, selB}}}},
        {"C_CATH", {{"3.40.50.x", {selA}}, {"x.x.x", {selB}}}},
        {"C_IDXGRP", {{"-2147483648", {selRes1}}, {"2147483647", {selRes2}}}},
        {"C_SEQ_PROB_ALA", {{"  0.75  ", {selA}}}},
        {"SA_SRC", {{"ligand_src", {selB}}}},
        {"C_IDX", {{"false", {grp1, grp2, grp2b, grp3}}, {"true", {clearGrp1}}}},
    };

    // Case A: distinct originalResId
    {
      vector<int> origRes(base.n());
      for (size_t i = 0; i < base.n(); ++i) origRes[i] = base.site.resId[i];
      auto r = base, o = base;
      ref_cond::applyConditions(r, spec, origRes);
      rfd4p::conditions::applyConditions(o, spec, origRes);
      assertAtomArrayBitExact(r, o, "apply_all_dtypes");
    }
    // Case B: aliased &originalResId == &a.site.resId
    {
      auto r = base, o = base;
      ref_cond::applyConditions(r, spec, r.site.resId);
      rfd4p::conditions::applyConditions(o, spec, o.site.resId);
      assertAtomArrayBitExact(r, o, "apply_aliased_origResId");
    }
    // Case C: wrong-size originalResId (empty)
    {
      auto r = base, o = base;
      ref_cond::applyConditions(r, spec, {});
      rfd4p::conditions::applyConditions(o, spec, {});
      assertAtomArrayBitExact(r, o, "apply_empty_origResId");
    }
    // Case D: sync_index_groups with > 256 unique (default, given) pairs including INT_MIN/INT_MAX
    {
      auto r = makeProteinAtoms(400, 4, 1);
      vector<int> given(400);
      for (size_t i = 0; i < 400; ++i) {
        if (i == 0) given[i] = INT_MIN;
        else if (i == 1) given[i] = INT_MAX;
        else given[i] = static_cast<int>(i) - 200;
      }
      r.ann.ints["condition_index-group_1_token"] = given;
      auto o = r;
      rfd4p::conditions::Spec idxSpec = {
          {"C_IDX", {{"false", {{"sel('A/*/[1-10]/*')", "gA", true, 2}}}}}};
      ref_cond::applyConditions(r, idxSpec, r.site.resId);
      rfd4p::conditions::applyConditions(o, idxSpec, o.site.resId);
      assertAtomArrayBitExact(r, o, "apply_sync_gt256_extremes");
    }
  }

  // 7. Exact refusal parity across ALL RC_COUNT refusal paths
  for (int c = 0; c < RC_COUNT; ++c) {
    const ChildResult r = spawnRefusal(argv0, "ref", c);
    const ChildResult o = spawnRefusal(argv0, "opt", c);
    requireMsg(r.exitCode != 0 && o.exitCode != 0,
               "refusal case " + std::to_string(c) + " must exit non-zero (ref=" +
                   std::to_string(r.exitCode) + ", opt=" + std::to_string(o.exitCode) + ")");
    requireMsg(r.exitCode == o.exitCode,
               "refusal case " + std::to_string(c) + " exitCode mismatch");
    requireMsg(r.stderrText == o.stderrText,
               "refusal case " + std::to_string(c) + " stderr mismatch:\n  ref: [" +
                   r.stderrText + "]\n  opt: [" + o.stderrText + "]");
  }
}

// ------------------------------------------------------------ Randomized fuzzing
void testRandomizedFuzz() {
  Rng rng(0xC0D171075ULL);

  // Fuzz assertCoordinateGroups (300 trials: dense, sparse, negatives, INT_MAX/INT_MIN)
  for (int t = 0; t < 300; ++t) {
    const size_t n = static_cast<size_t>(rng.range(0, 180));
    auto r = makeProteinAtoms(n, 2, 1);
    const bool hasAbs = (rng.nextU64() & 1u) != 0;
    const bool sparse = (t % 3 == 0);
    const int baseId = sparse ? 100000 : 1;
    const int nGrps = rng.range(1, 25);

    vector<int> oldG(n, -1), newG(n, -1);
    if (hasAbs) {
      r.ann.floats["condition_coordinate_1_atom"].assign(n * 3, NAN);
    }
    r.ann.floats["condition_InternalCoordinate_1_atom"].resize(n * 3);
    for (size_t i = 0; i < n; ++i) {
      const int pick = rng.range(0, 4);
      if (hasAbs && pick == 0) {
        r.ann.floats["condition_coordinate_1_atom"][i * 3] = static_cast<double>(i);
        r.ann.floats["condition_coordinate_1_atom"][i * 3 + 1] = -0.0;
        r.ann.floats["condition_coordinate_1_atom"][i * 3 + 2] = 1.0;
        oldG[i] = 0;
        newG[i] = 0;
      } else if (pick == 1) {
        oldG[i] = (rng.nextU64() & 1u) ? -1 : INT_MIN;
        newG[i] = (rng.nextU64() & 1u) ? -1 : baseId + rng.range(0, nGrps - 1);
      } else {
        const int og = (rng.range(0, 30) == 0 && sparse) ? INT_MAX : baseId + rng.range(0, nGrps - 1);
        oldG[i] = og;
        if (rng.range(0, 3) == 0) newG[i] = baseId + rng.range(0, nGrps - 1);
        else newG[i] = og;
      }
      r.ann.floats["condition_InternalCoordinate_1_atom"][i * 3] = static_cast<double>(i) + 0.25;
      r.ann.floats["condition_InternalCoordinate_1_atom"][i * 3 + 1] = -static_cast<double>(i);
      r.ann.floats["condition_InternalCoordinate_1_atom"][i * 3 + 2] = 7.5;
    }
    // Occasionally test identical groups or pure permutation of IDs
    if (t % 7 == 0) newG = oldG;
    auto o = r;
    ref_cond::assertCoordinateGroups(r, newG, oldG);
    rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
    assertAtomArrayBitExact(r, o, "fuzz_assert");
  }

  // Fuzz separateCoordinateGroups (150 trials)
  for (int t = 0; t < 150; ++t) {
    const int nArr = rng.range(1, 5);
    vector<rfd4p::atoms::AtomArray> refArr;
    refArr.reserve(static_cast<size_t>(nArr));
    for (int k = 0; k < nArr; ++k) {
      const size_t n = static_cast<size_t>(rng.range(0, 120));
      auto a = makeProteinAtoms(n, 2, 1);
      const bool hasGrp = (rng.range(0, 3) != 0);
      const bool sparse = ((t + k) % 3 == 0);
      const int nGrps = rng.range(1, 30);
      if (hasGrp) {
        vector<int> g(n);
        for (size_t i = 0; i < n; ++i) {
          const int mode = rng.range(0, 4);
          if (mode == 0) g[i] = -1;
          else if (mode == 1) g[i] = 0;
          else if (mode == 2 && sparse) g[i] = INT_MIN;
          else g[i] = (sparse ? 200000 : 1) + rng.range(0, nGrps - 1);
        }
        a.ann.ints["condition_CoordinateGroup_1_atom"] = g;
        if (rng.nextU64() & 1u) {
          vector<double> ic(n * 3, NAN);
          for (size_t i = 0; i < n; ++i) {
            if (g[i] > 0) {
              ic[i * 3] = 1.0;
              ic[i * 3 + 1] = 2.0;
              ic[i * 3 + 2] = 3.0;
            }
          }
          a.ann.floats["condition_InternalCoordinate_1_atom"] = std::move(ic);
        }
      } else if (rng.nextU64() & 1u) {
        a.ann.floats["condition_InternalCoordinate_1_atom"].assign(n * 3, NAN);
      }
      refArr.push_back(std::move(a));
    }
    auto optArr = refArr;
    ref_cond::separateCoordinateGroups(refArr);
    rfd4p::conditions::separateCoordinateGroups(optArr);
    for (size_t k = 0; k < refArr.size(); ++k) {
      assertAtomArrayBitExact(refArr[k], optArr[k], "fuzz_separate");
    }
  }

  // Fuzz applyConditions (100 trials)
  for (int t = 0; t < 100; ++t) {
    const size_t n = static_cast<size_t>(rng.range(8, 120));
    auto r = makeProteinAtoms(n, 3, 4);
    if (rng.nextU64() & 1u) {
      vector<int> given(n);
      for (size_t i = 0; i < n; ++i) given[i] = rng.range(-5, 30);
      r.ann.ints["condition_index-group_1_token"] = std::move(given);
    }
    if (rng.nextU64() & 1u) {
      vector<int> cg(n);
      vector<double> ic(n * 3, NAN);
      for (size_t i = 0; i < n; ++i) {
        cg[i] = rng.range(0, 2) == 0 ? -1 : rng.range(1, 10);
        if (cg[i] > 0) { ic[i * 3] = 1.0; ic[i * 3 + 1] = 2.0; ic[i * 3 + 2] = 3.0; }
      }
      r.ann.ints["condition_CoordinateGroup_1_atom"] = std::move(cg);
      r.ann.floats["condition_InternalCoordinate_1_atom"] = std::move(ic);
    }
    rfd4p::conditions::Spec spec;
    spec.push_back({"C_CRD", {{"true", {{"sel('A')", "", false, 1}}},
                              {"false", {{"sel('A/*/[1-2]/*')", "", false, 1}}}}});
    spec.push_back({"C_CRDGRP", {{"5", {{"sel('A/*/[1]/*')", "", false, 1}}},
                                 {"null", {{"sel('A/*/[2]/*')", "", false, 1}}}}});
    spec.push_back({"C_SEC", {{"HELIX", {{"sel('A')", "", false, 1}}},
                              {"SHEET", {{"sel('B')", "", false, 1}}}}});
    spec.push_back({"C_IDX", {{"false", {{"sel('B/*/[1-2]/*')", "g1", true, 2},
                                         {"sel('C/*/[1]/*')", "g2", true, 2}}}}});
    auto o = r;
    ref_cond::applyConditions(r, spec, r.site.resId);
    rfd4p::conditions::applyConditions(o, spec, o.site.resId);
    assertAtomArrayBitExact(r, o, "fuzz_apply");
  }
}

// ------------------------------------------------------------ Paired ABBA benchmark
struct BenchResult {
  const char* name;
  double medRefMs;
  double medOptMs;
  double speedup;
};

template <class FnRef, class FnOpt>
BenchResult runAbba(const char* name, int innerReps, FnRef&& fnRef, FnOpt&& fnOpt) {
  // Warmup
  fnRef();
  fnOpt();

  constexpr int kCycles = 10;
  vector<double> refMs, optMs;
  refMs.reserve(kCycles);
  optMs.reserve(kCycles);

  auto timeNs = [&](auto&& fn) -> double {
    const auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < innerReps; ++r) fn();
    const auto t1 = std::chrono::steady_clock::now();
    return std::chrono::duration<double, std::milli>(t1 - t0).count() /
           static_cast<double>(innerReps);
  };

  for (int c = 0; c < kCycles; ++c) {
    // Paired ABBA: A1, B1, B2, A2
    const double a1 = timeNs(fnRef);
    const double b1 = timeNs(fnOpt);
    const double b2 = timeNs(fnOpt);
    const double a2 = timeNs(fnRef);
    refMs.push_back(0.5 * (a1 + a2));
    optMs.push_back(0.5 * (b1 + b2));
  }

  std::sort(refMs.begin(), refMs.end());
  std::sort(optMs.begin(), optMs.end());
  const double medRef = 0.5 * (refMs[kCycles / 2 - 1] + refMs[kCycles / 2]);
  const double medOpt = 0.5 * (optMs[kCycles / 2 - 1] + optMs[kCycles / 2]);
  return {name, medRef, medOpt, medRef / std::max(medOpt, 1e-12)};
}

template <class PrepFn, class FnRef, class FnOpt>
BenchResult runAbbaPrepared(const char* name, int innerReps, PrepFn&& prep, FnRef&& fnRef,
                            FnOpt&& fnOpt) {
  prep();
  fnRef();
  prep();
  fnOpt();

  constexpr int kCycles = 10;
  vector<double> refMs, optMs;
  refMs.reserve(kCycles);
  optMs.reserve(kCycles);

  auto timeOnce = [&](auto&& fn) -> double {
    prep();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    return std::chrono::duration<double, std::milli>(t1 - t0).count() /
           static_cast<double>(innerReps);
  };

  for (int c = 0; c < kCycles; ++c) {
    // Paired ABBA: A1, B1, B2, A2
    const double a1 = timeOnce(fnRef);
    const double b1 = timeOnce(fnOpt);
    const double b2 = timeOnce(fnOpt);
    const double a2 = timeOnce(fnRef);
    refMs.push_back(0.5 * (a1 + a2));
    optMs.push_back(0.5 * (b1 + b2));
  }

  std::sort(refMs.begin(), refMs.end());
  std::sort(optMs.begin(), optMs.end());
  const double medRef = 0.5 * (refMs[kCycles / 2 - 1] + refMs[kCycles / 2]);
  const double medOpt = 0.5 * (optMs[kCycles / 2 - 1] + optMs[kCycles / 2]);
  return {name, medRef, medOpt, medRef / std::max(medOpt, 1e-12)};
}

void runBenchmarks() {
  vector<BenchResult> rows;
  uint64_t sink = 0;

  // 1. assert_tiny_n16_g4 (tiny workload zero-regression check)
  {
    auto base = makeProteinAtoms(16, 1, 4);
    base.ann.floats["condition_InternalCoordinate_1_atom"].assign(48, 1.25);
    vector<int> oldG(16), newG(16);
    for (size_t i = 0; i < 16; ++i) {
      oldG[i] = static_cast<int>(i / 4) + 1;
      newG[i] = (i == 15) ? -1 : oldG[i];
    }
    auto r = base, o = base;
    ref_cond::assertCoordinateGroups(r, newG, oldG);
    rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
    assertAtomArrayBitExact(r, o, "bench_assert_tiny");

    constexpr int kReps = 500;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    const vector<double> icInit = base.ann.floats["condition_InternalCoordinate_1_atom"];
    rows.push_back(runAbbaPrepared(
        "assert_tiny_n16_g4", kReps,
        [&] {
          for (auto& w : batch) w.ann.floats["condition_InternalCoordinate_1_atom"] = icInit;
        },
        [&] {
          for (auto& w : batch) {
            ref_cond::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        }));
  }

  // 2. assert_dense_n8k_g250
  {
    constexpr size_t N = 8000;
    auto base = makeProteinAtoms(N, 4, 4);
    base.ann.floats["condition_coordinate_1_atom"].assign(N * 3, NAN);
    base.ann.floats["condition_InternalCoordinate_1_atom"].assign(N * 3, 2.5);
    vector<int> oldG(N), newG(N);
    for (size_t i = 0; i < N; ++i) {
      oldG[i] = static_cast<int>(i % 250) + 1;
      newG[i] = (i % 40 == 0) ? -1 : oldG[i];
    }
    auto r = base, o = base;
    ref_cond::assertCoordinateGroups(r, newG, oldG);
    rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
    assertAtomArrayBitExact(r, o, "bench_assert_dense_n8k_g250");

    constexpr int kReps = 5;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    const vector<double> icInit = base.ann.floats["condition_InternalCoordinate_1_atom"];
    rows.push_back(runAbbaPrepared(
        "assert_dense_n8k_g250", kReps,
        [&] {
          for (auto& w : batch) w.ann.floats["condition_InternalCoordinate_1_atom"] = icInit;
        },
        [&] {
          for (auto& w : batch) {
            ref_cond::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        }));
  }

  // 3. assert_dense_n8k_g500_same (unchanged groups -> allEqual fast path)
  {
    constexpr size_t N = 8000;
    auto base = makeProteinAtoms(N, 4, 4);
    base.ann.floats["condition_InternalCoordinate_1_atom"].assign(N * 3, 3.5);
    vector<int> oldG(N);
    for (size_t i = 0; i < N; ++i) oldG[i] = (i % 10 == 0) ? -1 : static_cast<int>(i % 500) + 1;
    vector<int> newG = oldG;
    auto r = base, o = base;
    ref_cond::assertCoordinateGroups(r, newG, oldG);
    rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
    assertAtomArrayBitExact(r, o, "bench_assert_same");

    constexpr int kReps = 3;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    const vector<double> icInit = base.ann.floats["condition_InternalCoordinate_1_atom"];
    rows.push_back(runAbbaPrepared(
        "assert_dense_n8k_g500_same", kReps,
        [&] {
          for (auto& w : batch) w.ann.floats["condition_InternalCoordinate_1_atom"] = icInit;
        },
        [&] {
          for (auto& w : batch) {
            ref_cond::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        }));
  }

  // 4. assert_sparse_n8k_g400 (sparse high IDs)
  {
    constexpr size_t N = 8000;
    auto base = makeProteinAtoms(N, 4, 4);
    base.ann.floats["condition_InternalCoordinate_1_atom"].assign(N * 3, 4.5);
    vector<int> oldG(N), newG(N);
    for (size_t i = 0; i < N; ++i) {
      oldG[i] = 500000 + static_cast<int>(i % 400);
      newG[i] = (i % 64 == 0) ? -1 : (500000 + static_cast<int>((i + 1) % 400));
    }
    auto r = base, o = base;
    ref_cond::assertCoordinateGroups(r, newG, oldG);
    rfd4p::conditions::assertCoordinateGroups(o, newG, oldG);
    assertAtomArrayBitExact(r, o, "bench_assert_sparse");

    constexpr int kReps = 3;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    const vector<double> icInit = base.ann.floats["condition_InternalCoordinate_1_atom"];
    rows.push_back(runAbbaPrepared(
        "assert_sparse_n8k_g400", kReps,
        [&] {
          for (auto& w : batch) w.ann.floats["condition_InternalCoordinate_1_atom"] = icInit;
        },
        [&] {
          for (auto& w : batch) {
            ref_cond::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::assertCoordinateGroups(w, newG, oldG);
            sink += static_cast<uint64_t>(
                std::isnan(w.ann.floats["condition_InternalCoordinate_1_atom"][0]));
          }
        }));
  }

  // 5. separate_4x4k_g200
  {
    vector<rfd4p::atoms::AtomArray> baseArr;
    for (int k = 0; k < 4; ++k) {
      auto a = makeProteinAtoms(4000, 2, 4);
      vector<int> g(4000);
      vector<double> ic(12000, NAN);
      for (size_t i = 0; i < 4000; ++i) {
        g[i] = (i % 15 == 0) ? -1 : static_cast<int>((i * 13 + static_cast<size_t>(k)) % 200) + 1;
        if (g[i] > 0) { ic[i * 3] = 1.0; ic[i * 3 + 1] = 2.0; ic[i * 3 + 2] = 3.0; }
      }
      a.ann.ints["condition_CoordinateGroup_1_atom"] = std::move(g);
      a.ann.floats["condition_InternalCoordinate_1_atom"] = std::move(ic);
      baseArr.push_back(std::move(a));
    }
    auto r = baseArr, o = baseArr;
    ref_cond::separateCoordinateGroups(r);
    rfd4p::conditions::separateCoordinateGroups(o);
    for (size_t k = 0; k < r.size(); ++k) assertAtomArrayBitExact(r[k], o[k], "bench_separate_g200");

    constexpr int kReps = 5;
    vector<vector<rfd4p::atoms::AtomArray>> batch(kReps, baseArr);
    rows.push_back(runAbbaPrepared(
        "separate_4x4k_g200", kReps,
        [&] {
          for (auto& arr : batch) {
            for (size_t k = 0; k < 4; ++k) {
              arr[k].ann.ints["condition_CoordinateGroup_1_atom"] =
                  baseArr[k].ann.ints["condition_CoordinateGroup_1_atom"];
            }
          }
        },
        [&] {
          for (auto& arr : batch) {
            ref_cond::separateCoordinateGroups(arr);
            sink += static_cast<uint64_t>(arr[3].ann.ints["condition_CoordinateGroup_1_atom"][1]);
          }
        },
        [&] {
          for (auto& arr : batch) {
            rfd4p::conditions::separateCoordinateGroups(arr);
            sink += static_cast<uint64_t>(arr[3].ann.ints["condition_CoordinateGroup_1_atom"][1]);
          }
        }));
  }

  // 6. separate_4x4k_noann
  {
    vector<rfd4p::atoms::AtomArray> baseArr;
    for (int k = 0; k < 4; ++k) {
      auto a = makeProteinAtoms(4000, 2, 4);
      a.ann.floats["condition_coordinate_1_atom"].assign(12000, 1.0);
      a.ann.floats["condition_InternalCoordinate_1_atom"].assign(12000, NAN);
      baseArr.push_back(std::move(a));
    }
    auto r = baseArr, o = baseArr;
    ref_cond::separateCoordinateGroups(r);
    rfd4p::conditions::separateCoordinateGroups(o);
    for (size_t k = 0; k < r.size(); ++k) assertAtomArrayBitExact(r[k], o[k], "bench_separate_noann");

    rows.push_back(runAbba(
        "separate_4x4k_noann", 50,
        [&] {
          ref_cond::separateCoordinateGroups(r);
          sink += r.size();
        },
        [&] {
          rfd4p::conditions::separateCoordinateGroups(o);
          sink += o.size();
        }));
  }

  // 7. apply_crd_20arms_n4k_g150
  {
    constexpr size_t N = 4000;
    auto base = makeProteinAtoms(N, 4, 4);
    vector<int> cg(N);
    vector<double> ic(N * 3, NAN);
    for (size_t i = 0; i < N; ++i) {
      cg[i] = static_cast<int>(i % 150) + 1;
      ic[i * 3] = 1.0; ic[i * 3 + 1] = 2.0; ic[i * 3 + 2] = 3.0;
    }
    base.ann.ints["condition_CoordinateGroup_1_atom"] = std::move(cg);
    base.ann.floats["condition_InternalCoordinate_1_atom"] = std::move(ic);
    vector<rfd4p::conditions::Entry> entries;
    for (int k = 1; k <= 20; ++k) {
      entries.push_back({"res_id == " + std::to_string(k * 5), "", false, 1});
    }
    rfd4p::conditions::Spec spec = {{"C_CRD", {{"true", entries}}}};
    auto r = base, o = base;
    ref_cond::applyConditions(r, spec, r.site.resId);
    rfd4p::conditions::applyConditions(o, spec, o.site.resId);
    assertAtomArrayBitExact(r, o, "bench_apply_crd_20arms");

    auto w = base;
    rows.push_back(runAbbaPrepared(
        "apply_crd_20arms_n4k_g150", 1,
        [&] { w.ann = base.ann; },
        [&] {
          ref_cond::applyConditions(w, spec, w.site.resId);
          sink += static_cast<uint64_t>(w.ann.ints["condition_CoordinateGroup_1_atom"][0]);
        },
        [&] {
          rfd4p::conditions::applyConditions(w, spec, w.site.resId);
          sink += static_cast<uint64_t>(w.ann.ints["condition_CoordinateGroup_1_atom"][0]);
        }));
  }

  // 7b. apply_crdgrp_n6k_g200 (C_CRDGRP reassign + intcrd preservation)
  {
    constexpr size_t N = 6000;
    auto base = makeProteinAtoms(N, 4, 4);
    vector<int> cg(N);
    vector<double> ic(N * 3, NAN);
    for (size_t i = 0; i < N; ++i) {
      cg[i] = static_cast<int>(i % 200) + 1;
      ic[i * 3] = 1.5; ic[i * 3 + 1] = 2.5; ic[i * 3 + 2] = 3.5;
    }
    base.ann.ints["condition_CoordinateGroup_1_atom"] = std::move(cg);
    base.ann.floats["condition_InternalCoordinate_1_atom"] = std::move(ic);
    rfd4p::conditions::Spec spec = {
        {"C_CRDGRP",
         {{"501", {{"res_id == 1", "", false, 1}, {"res_id == 2", "", false, 1}}},
          {"null", {{"res_id == 3", "", false, 1}}}}}};
    auto r = base, o = base;
    ref_cond::applyConditions(r, spec, r.site.resId);
    rfd4p::conditions::applyConditions(o, spec, o.site.resId);
    assertAtomArrayBitExact(r, o, "bench_apply_crdgrp_n6k_g200");

    constexpr int kReps = 2;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    rows.push_back(runAbbaPrepared(
        "apply_crdgrp_n6k_g200", kReps,
        [&] { for (auto& w : batch) w.ann = base.ann; },
        [&] {
          for (auto& w : batch) {
            ref_cond::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_CoordinateGroup_1_atom"][0]);
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_CoordinateGroup_1_atom"][0]);
          }
        }));
  }

  // 8. apply_idx_sync_n8k_g400 (C_IDX: false + sync_index_groups >256 unique pairs)
  {
    constexpr size_t N = 8000;
    auto base = makeProteinAtoms(N, 4, 4);
    vector<int> given(N);
    for (size_t i = 0; i < N; ++i) given[i] = static_cast<int>(i / 10);
    base.ann.ints["condition_index-group_1_token"] = std::move(given);
    vector<rfd4p::conditions::Entry> entries;
    for (int k = 0; k < 20; ++k) {
      entries.push_back({"res_id == " + std::to_string(k + 1), "grp_" + std::to_string(k), true, 2});
    }
    rfd4p::conditions::Spec spec = {{"C_IDX", {{"false", entries}}}};
    auto r = base, o = base;
    ref_cond::applyConditions(r, spec, r.site.resId);
    rfd4p::conditions::applyConditions(o, spec, o.site.resId);
    assertAtomArrayBitExact(r, o, "bench_apply_idx_sync");

    constexpr int kReps = 2;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    rows.push_back(runAbbaPrepared(
        "apply_idx_sync_n8k_g400", kReps,
        [&] { for (auto& w : batch) w.ann = base.ann; },
        [&] {
          for (auto& w : batch) {
            ref_cond::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_index-group_1_token"][0]);
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_index-group_1_token"][0]);
          }
        }));
  }

  // 9. apply_bulk_1body_n8k (bulk centroid + cath + sec + seq + hot + seq_prob)
  {
    constexpr size_t N = 8000;
    auto base = makeProteinAtoms(N, 4, 4);
    rfd4p::conditions::Entry selA{"sel('A')", "", false, 1};
    rfd4p::conditions::Entry selB{"sel('B')", "", false, 1};
    rfd4p::conditions::Entry selC{"sel('C')", "", false, 1};
    rfd4p::conditions::Entry selD{"sel('D')", "", false, 1};
    vector<rfd4p::conditions::Entry> all4 = {selA, selB, selC, selD};
    rfd4p::conditions::Spec spec = {
        {"C_CENTROID", {{"1.5, -2.25, 3.75", all4}}},
        {"C_CATH", {{"3.40.50.x", all4}}},
        {"C_SEC", {{"HELIX", all4}}},
        {"C_SEQ", {{"false", all4}}},
        {"C_HOT", {{"true", all4}}},
        {"C_SEQ_PROB_ALA", {{"0.5", all4}}},
    };
    auto r = base, o = base;
    ref_cond::applyConditions(r, spec, r.site.resId);
    rfd4p::conditions::applyConditions(o, spec, o.site.resId);
    assertAtomArrayBitExact(r, o, "bench_apply_bulk_1body");

    constexpr int kReps = 2;
    vector<rfd4p::atoms::AtomArray> batch(kReps, base);
    rows.push_back(runAbbaPrepared(
        "apply_bulk_1body_n8k", kReps,
        [&] { for (auto& w : batch) w.ann = base.ann; },
        [&] {
          for (auto& w : batch) {
            ref_cond::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_hotspot_1_atom"][0]);
          }
        },
        [&] {
          for (auto& w : batch) {
            rfd4p::conditions::applyConditions(w, spec, w.site.resId);
            sink += static_cast<uint64_t>(w.ann.ints["condition_hotspot_1_atom"][0]);
          }
        }));
  }

  // 10. normalize_cath_x2000
  {
    const vector<string> labels = {
        "x.x.x", "x.x.x.x", "1.x.x", "3.x.x.x", "1.10.x",
        "3.40.x.x", "1.10.10", "3.40.50", "3.40.50.x", "6.20.x"};
    for (const string& s : labels) {
      require(rfd4p::conditions::normalizeCatLabel(s) == ref_cond::normalizeCatLabel(s),
              "bench_normalize_cath parity");
    }
    rows.push_back(runAbba(
        "normalize_cath_x2000", 5,
        [&] {
          for (int i = 0; i < 2000; ++i) {
            sink += ref_cond::normalizeCatLabel(labels[static_cast<size_t>(i) % labels.size()]).size();
          }
        },
        [&] {
          for (int i = 0; i < 2000; ++i) {
            sink += rfd4p::conditions::normalizeCatLabel(labels[static_cast<size_t>(i) % labels.size()]).size();
          }
        }));
  }

  std::cout << "\n=== 10-Cycle Paired ABBA Benchmark (median ms, sink=" << sink << ") ===\n";
  std::cout << std::left << std::setw(28) << "Workload" << std::right << std::setw(12)
            << "Ref (ms)" << std::setw(12) << "Opt (ms)" << std::setw(12) << "Speedup" << "\n";
  std::cout << string(64, '-') << "\n";
  std::cout << std::fixed << std::setprecision(4);
  for (const auto& row : rows) {
    std::cout << std::left << std::setw(28) << row.name << std::right << std::setw(12)
              << row.medRefMs << std::setw(12) << row.medOptMs << std::setw(11)
              << std::setprecision(2) << row.speedup << "x\n" << std::setprecision(4);
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc >= 4 && std::strcmp(argv[1], "__refuse_child") == 0) {
    const int id = std::atoi(argv[3]);
    if (std::strcmp(argv[2], "ref") == 0) runRefusalCase<true>(id);
    else runRefusalCase<false>(id);
    return 0;
  }

  testUnitAndEdgeCases(argv[0]);
  testRandomizedFuzz();
  std::cout << "Parity PASS (" << g_checks << " checks, " << RC_COUNT
            << " exact refusal cases verified)\n";

  bool runBench = true;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--no-bench") == 0) runBench = false;
  }
  if (runBench) runBenchmarks();
  return 0;
}
