// Standalone 0-ULP bit-exact parity, edge-case, and 10-cycle paired ABBA benchmark test
// for rfd4p/featurise/fresh.h against verbatim 4014fd17 baseline (ref_fresh).
//
// Compile & run (debug parity):
//   g++ -O1 -std=c++20 -Wall -Wextra -D_USE_MATH_DEFINES -D_GLIBCXX_ASSERTIONS -D_GLIBCXX_DEBUG -pthread
//     -I. -Ifeaturise -Irfd4p/featurise rfd4p/featurise/fresh_perf_parity_test.cpp -o /tmp/fresh_perf_parity_test && /tmp/fresh_perf_parity_test
//
// Compile & run (release parity + 10-cycle ABBA benchmark):
//   g++ -O2 -DNDEBUG -std=c++20 -Wall -Wextra -D_USE_MATH_DEFINES -ffp-contract=off -pthread
//     -I. -Ifeaturise -Irfd4p/featurise rfd4p/featurise/fresh_perf_parity_test.cpp -o /tmp/fresh_perf_parity_test && /tmp/fresh_perf_parity_test --bench

#include "fresh.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Verbatim 4014fd17 stock implementation isolated in rfd4p::ref_fresh.
namespace rfd4p {
namespace ref_fresh {

using std::string;
using std::vector;

/** Python's `random.Random(seed)`, as far as atomworks draws from it (pyrandom.js). */
struct PyRandom {
  uint32_t mt[624];
  int mti = 625;
  explicit PyRandom(uint64_t seed) {
    vector<uint32_t> key;
    do { key.push_back((uint32_t)(seed & 0xffffffffu)); seed >>= 32; } while (seed);
    initByArray(key);
  }
  void initGenrand(uint32_t s) {
    mt[0] = s;
    for (int i = 1; i < 624; ++i) mt[i] = 1812433253u * (mt[i - 1] ^ (mt[i - 1] >> 30)) + (uint32_t)i;
    mti = 624;
  }
  void initByArray(const vector<uint32_t>& key) {
    initGenrand(19650218u);
    int i = 1, j = 0;
    for (int k = std::max<int>(624, (int)key.size()); k > 0; --k) {
      mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1664525u)) + key[j] + (uint32_t)j;
      ++i; ++j;
      if (i >= 624) { mt[0] = mt[623]; i = 1; }
      if (j >= (int)key.size()) j = 0;
    }
    for (int k = 623; k > 0; --k) {
      mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1566083941u)) - (uint32_t)i;
      ++i;
      if (i >= 624) { mt[0] = mt[623]; i = 1; }
    }
    mt[0] = 0x80000000u;
  }
  uint32_t genrand() {
    if (mti >= 624) {
      auto mag = [](uint32_t y) { return (y & 1u) ? 0x9908b0dfu : 0u; };
      int kk = 0;
      for (; kk < 624 - 397; ++kk) {
        const uint32_t y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
        mt[kk] = mt[kk + 397] ^ (y >> 1) ^ mag(y);
      }
      for (; kk < 623; ++kk) {
        const uint32_t y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
        mt[kk] = mt[kk + (397 - 624)] ^ (y >> 1) ^ mag(y);
      }
      const uint32_t y = (mt[623] & 0x80000000u) | (mt[0] & 0x7fffffffu);
      mt[623] = mt[396] ^ (y >> 1) ^ mag(y);
      mti = 0;
    }
    uint32_t y = mt[mti++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    y ^= y >> 18;
    return y;
  }
  uint32_t getrandbits(int k) { return genrand() >> (32 - k); }
  uint32_t randbelow(uint32_t n) {
    int k = 0;
    for (uint32_t v = n; v; v >>= 1) ++k;
    uint32_t r = getrandbits(k);
    while (r >= n) r = getrandbits(k);
    return r;
  }
  template <class T>
  void shuffle(vector<T>& x) {
    for (int i = (int)x.size() - 1; i > 0; --i) std::swap(x[i], x[randbelow((uint32_t)i + 1)]);
  }
};

struct TAtom { string name, alt, element; int charge = 0; bool leaving = false; };
struct Template { string type; vector<TAtom> atoms; };

inline const vector<string>* col(const cif::Block& b, const string& cat, const string& key) {
  auto c = b.find(cat);
  if (c == b.end()) return nullptr;
  auto it = c->second.find(key);
  return it == c->second.end() ? nullptr : &it->second;
}
inline string cell(const vector<string>* v, size_t i, const string& fallback = string()) {
  return v && i < v->size() ? (*v)[i] : fallback;
}
inline bool unsetValue(const string& v) { return v.empty() || v == "." || v == "?"; }
inline string upperOf(string s) { for (char& c : s) c = (char)toupper((unsigned char)c); return s; }
inline string lowerOf(string s) { for (char& c : s) c = (char)tolower((unsigned char)c); return s; }

/** A component's template: the generated standard set, else a fetched or the file's `_chem_comp_atom`. */
struct Lookup {
  struct FastTemplate {
    string type;
    vector<TAtom> atoms;
    vector<string> chargeStr;
    std::unordered_map<string, int> byName;
    std::unordered_map<string, int> byAlt;
  };
  static const std::unordered_map<string, FastTemplate>& stdTemplates() {
    static const auto tbl = [] {
      std::unordered_map<string, FastTemplate> m;
      m.reserve(tables::CCD_TEMPLATES.size() * 2);
      for (const auto& [code, st] : tables::CCD_TEMPLATES) {
        FastTemplate ft;
        ft.type = st.type;
        ft.atoms.reserve(st.atoms.size());
        ft.chargeStr.reserve(st.atoms.size());
        ft.byName.reserve(st.atoms.size() * 2);
        ft.byAlt.reserve(st.atoms.size() * 2);
        for (size_t i = 0; i < st.atoms.size(); ++i) {
          const auto& a = st.atoms[i];
          ft.atoms.push_back({a.name, a.alt, a.element, a.charge, a.leaving});
          ft.chargeStr.push_back(std::to_string(a.charge));
          ft.byName.emplace(a.name, (int)i);
          ft.byAlt.emplace(a.alt, (int)i);
        }
        m.emplace(code, std::move(ft));
      }
      return m;
    }();
    return tbl;
  }
  std::map<string, FastTemplate> fromCat;
  std::map<string, string> types;
  void add(const cif::Block& b) {
    const vector<string>* ids = col(b, "chem_comp_atom", "comp_id");
    if (!ids) return;
    const vector<string>* typeSym = col(b, "chem_comp_atom", "type_symbol");
    const vector<string>* atomId = col(b, "chem_comp_atom", "atom_id");
    const vector<string>* alts = col(b, "chem_comp_atom", "alt_atom_id");
    const vector<string>* charges = col(b, "chem_comp_atom", "charge");
    const vector<string>* leavings = col(b, "chem_comp_atom", "pdbx_leaving_atom_flag");
    std::set<string> taken;
    for (const auto& [k, v] : fromCat) taken.insert(k);
    for (size_t r = 0; r < ids->size(); ++r) {
      const string& id = (*ids)[r];
      if (tables::CCD_TEMPLATES.count(id) || taken.count(id)) continue;
      const string element = upperOf(cell(typeSym, r));
      FastTemplate& t = fromCat[id];
      const string atom = cell(atomId, r);
      const string alt = alts ? cell(alts, r) : atom;
      const string charge = cell(charges, r);
      const int ch = unsetValue(charge) ? 0 : (int)strtol(charge.c_str(), nullptr, 10);
      const int idx = (int)t.atoms.size();
      t.atoms.push_back({atom, alt, element, ch, cell(leavings, r) == "Y"});
      t.chargeStr.push_back(std::to_string(ch));
      t.byName.emplace(atom, idx);
      t.byAlt.emplace(alt, idx);
    }
  }
  void addTypes(const cif::Block& b) {
    const vector<string>* ids = col(b, "chem_comp", "id");
    const vector<string>* tcol = col(b, "chem_comp", "type");
    for (size_t r = 0; ids && r < ids->size(); ++r) types[(*ids)[r]] = upperOf(cell(tcol, r));
  }
  const FastTemplate* findFast(const string& code) const {
    const auto& st = stdTemplates();
    auto sit = st.find(code);
    if (sit != st.end()) return &sit->second;
    auto it = fromCat.find(code);
    return it == fromCat.end() ? nullptr : &it->second;
  }
  string typeOfFast(const string& code) const {
    const FastTemplate* ft = findFast(code);
    if (!ft) return string();
    if (!ft->type.empty()) return ft->type;
    auto ty = types.find(code);
    return ty != types.end() ? ty->second : string();
  }
  std::optional<Template> operator()(const string& code) const {
    const FastTemplate* ft = findFast(code);
    if (!ft) return std::nullopt;
    Template t{ft->type, ft->atoms};
    if (t.type.empty()) {
      auto ty = types.find(code);
      if (ty != types.end()) t.type = ty->second;
    }
    return t;
  }
};

inline std::pair<string, string> polymerizationAtoms(const string& type) {
  if (type.find("PEPTIDE") != string::npos) return {"C", "N"};
  if (type.find("DNA") != string::npos || type.find("RNA") != string::npos) return {"O3'", "P"};
  return {"", ""};
}

struct Row {
  string group, element, atom, alt, comp, chain, entity, auth, occupancy, b, charge;
  int seq = 0;
  bool labelled = false;
  double xyz[3];
};

[[noreturn]] inline void refuse(const string& what) {
  throw std::runtime_error(what);
}

/** `_validate_label_seq_ids`. */
inline void validateLabelSeqIds(const cif::Block& b) {
  const vector<string>* asym = col(b, "atom_site", "label_asym_id");
  const vector<string>* seq = col(b, "atom_site", "label_seq_id");
  const vector<string>* ent = col(b, "atom_site", "label_entity_id");
  if (!asym || !seq) return;
  static const string EMPTY_S;
  auto atRef = [](const vector<string>* v, size_t i) -> const string& {
    return v && i < v->size() ? (*v)[i] : EMPTY_S;
  };
  struct E { bool missing = false, present = false; string firstEnt; bool multiEnt = false; bool hasEnt = false; };
  std::map<string, E> byAsym;
  string prevAsym;
  E* curE = nullptr;
  const size_t n = asym->size();
  for (size_t i = 0; i < n; ++i) {
    const string& a = (*asym)[i];
    if (!curE || a != prevAsym) {
      prevAsym = a;
      curE = &byAsym[a];
    }
    const string& s = atRef(seq, i);
    if (s == "." || s == "?") curE->missing = true; else curE->present = true;
    if (ent) {
      const string& ev = atRef(ent, i);
      if (!curE->hasEnt) { curE->firstEnt = ev; curE->hasEnt = true; }
      else if (curE->firstEnt != ev) curE->multiEnt = true;
    }
  }
  for (const auto& [a, e] : byAsym) {
    if (e.missing && e.present) {
      refuse("CIF label_asym_id '" + a + "' mixes defined and missing label_seq_id values. Polymer members, "
             "including noncanonical monomers, require label_seq_id; standalone non-polymers must use a separate label_asym_id.");
    }
    if (ent && (!e.hasEnt || e.multiEnt)) refuse("CIF label_asym_id '" + a + "' maps to multiple label_entity_id values.");
  }
  std::unordered_map<string, string> types;
  const vector<string>* ids = col(b, "entity", "id");
  const vector<string>* etypes = col(b, "entity", "type");
  for (size_t r = 0; ids && r < ids->size(); ++r) {
    string t = lowerOf(cell(etypes, r));
    while (!t.empty() && isspace((unsigned char)t.back())) t.pop_back();
    while (!t.empty() && isspace((unsigned char)t.front())) t.erase(t.begin());
    types[(*ids)[r]] = std::move(t);
  }
  if (!ent || types.empty()) return;
  for (size_t i = 0; i < n; ++i) {
    const string& s = atRef(seq, i);
    if (s == "." || s == "?") {
      auto it = types.find(atRef(ent, i));
      if (it != types.end() && it->second == "polymer") {
        refuse("CIF polymer label_asym_id '" + (*asym)[i] + "' has missing label_seq_id values. Every polymer member, "
               "including noncanonical monomers, must have a sequence ID.");
      }
    }
  }
}

/** `select_altlocs_clash_aware(seed=0)` (fresh.js `selectAltlocsClashAware`). */
inline vector<Row> selectAltlocsClashAware(const vector<Row>& rows, const cif::Block& b, const Lookup& lookup) {
  auto isDefault = [](const string& a) { return a.empty() || a == "." || a == "?" || a == " "; };
  vector<char> isAlt(rows.size());
  bool any = false;
  for (size_t i = 0; i < rows.size(); ++i) { isAlt[i] = !isDefault(rows[i].alt); any = any || isAlt[i]; }
  if (!any) return rows;
  struct Group { string chain; int seq; vector<string> letterOrder; std::map<string, vector<size_t>> letters; };
  vector<Group> residues;
  std::map<std::pair<string, int>, size_t> index;
  for (size_t i = 0; i < rows.size(); ++i) {
    if (!isAlt[i]) continue;
    auto key = std::make_pair(rows[i].chain, rows[i].seq);
    auto it = index.find(key);
    if (it == index.end()) { index[key] = residues.size(); residues.push_back({rows[i].chain, rows[i].seq, {}, {}}); it = index.find(key); }
    Group& g = residues[it->second];
    if (!g.letters.count(rows[i].alt)) g.letterOrder.push_back(rows[i].alt);
    g.letters[rows[i].alt].push_back(i);
  }
  std::set<string> scBonds;
  if (const vector<string>* a1 = col(b, "struct_conn", "ptnr1_label_asym_id")) {
    for (size_t k = 0; k < a1->size(); ++k) {
      auto side = [&](int p) {
        const string pre = "ptnr" + std::to_string(p);
        string s = cell(col(b, "struct_conn", pre + "_label_seq_id"), k);
        if (s == ".") { const vector<string>* au = col(b, "struct_conn", pre + "_auth_seq_id"); if (au) s = cell(au, k); }
        return cell(col(b, "struct_conn", pre + "_label_asym_id"), k) + '\x00' + s + '\x00' +
               cell(col(b, "struct_conn", pre + "_label_atom_id"), k);
      };
      scBonds.insert(side(1) + '\x01' + side(2));
      scBonds.insert(side(2) + '\x01' + side(1));
    }
  }
  auto typeOf = [&](const string& comp) { return lookup.typeOfFast(comp); };
  auto bonded = [&](size_t i, size_t j) {
    const Row& a = rows[i];
    const Row& c = rows[j];
    const auto [outA, inA] = polymerizationAtoms(typeOf(a.comp));
    const auto [outB, inB] = polymerizationAtoms(typeOf(c.comp));
    if ((!outA.empty() && a.atom == outA && c.atom == inB) || (!outB.empty() && c.atom == outB && a.atom == inA)) return true;
    return scBonds.count(a.chain + '\x00' + std::to_string(a.seq) + '\x00' + a.atom + '\x01' + c.chain + '\x00' +
                         std::to_string(c.seq) + '\x00' + c.atom) > 0;
  };
  struct Item { size_t i, g; string letter; };
  vector<Item> valid;
  for (size_t g = 0; g < residues.size(); ++g) {
    for (const string& l : residues[g].letterOrder) {
      for (size_t i : residues[g].letters[l]) {
        if (std::isfinite(rows[i].xyz[0]) && std::isfinite(rows[i].xyz[1]) && std::isfinite(rows[i].xyz[2])) valid.push_back({i, g, l});
      }
    }
  }
  std::map<std::array<int64_t, 3>, vector<size_t>> grid;
  auto cellOf = [](const double* c) {
    std::array<int64_t, 3> out{};
    for (int k = 0; k < 3; ++k) {
      const double q = std::floor(c[k] / 5.0);
      // Keep +/-1 neighbour lookups inside signed int64 range.
      if (!std::isfinite(q) || q < (double)(INT64_MIN / 2) || q > (double)(INT64_MAX / 2))
        refuse("Coordinates out of range for altloc clash grid");
      out[k] = (int64_t)q;
    }
    return out;
  };
  for (size_t k = 0; k < valid.size(); ++k) grid[cellOf(rows[valid[k].i].xyz)].push_back(k);
  struct Clash { size_t gi; string li; size_t gj; string lj; };
  vector<Clash> clashList;
  std::set<string> seenClash, prefSeen;
  vector<std::pair<size_t, size_t>> prefs;
  for (size_t k = 0; k < valid.size(); ++k) {
    const double* c = rows[valid[k].i].xyz;
    const auto base = cellOf(c);
    for (int64_t dx = -1; dx <= 1; ++dx) for (int64_t dy = -1; dy <= 1; ++dy) for (int64_t dz = -1; dz <= 1; ++dz) {
      auto it = grid.find({base[0] + dx, base[1] + dy, base[2] + dz});
      if (it == grid.end()) continue;
      for (size_t m : it->second) {
        if (m <= k) continue;
        const Item& v = valid[k];
        const Item& w = valid[m];
        if (w.g == v.g) continue;
        const double* d2 = rows[w.i].xyz;
        const double d = lf::jsmath::hypot(c[0] - d2[0], c[1] - d2[1], c[2] - d2[2]);
        if (d <= 1.5 && !bonded(v.i, w.i)) {
          const string e1 = std::to_string(v.g) + "|" + v.letter + "|" + std::to_string(w.g) + "|" + w.letter;
          const string e2 = std::to_string(w.g) + "|" + w.letter + "|" + std::to_string(v.g) + "|" + v.letter;
          if (!seenClash.count(e1) && !seenClash.count(e2)) { seenClash.insert(e1); clashList.push_back({v.g, v.letter, w.g, w.letter}); }
        }
        if (d <= 5) {
          const Group& gv = residues[v.g];
          const Group& gw = residues[w.g];
          const bool less = gv.chain < gw.chain || (gv.chain == gw.chain && gv.seq < gw.seq);
          const size_t a = less ? v.g : w.g, c2 = less ? w.g : v.g;
          const string pk = std::to_string(a) + "|" + std::to_string(c2);
          if (!prefSeen.count(pk)) { prefSeen.insert(pk); prefs.push_back({a, c2}); }
        }
      }
    }
  }
  std::set<std::pair<size_t, size_t>> prefPairs;
  for (auto [a, c2] : prefs) { prefPairs.insert({a, c2}); prefPairs.insert({c2, a}); }
  std::map<std::pair<size_t, string>, std::set<std::pair<size_t, string>>> clashes;
  for (const Clash& c : clashList) {
    if (prefPairs.count({c.gi, c.gj})) continue;
    clashes[{c.gi, c.li}].insert({c.gj, c.lj});
    clashes[{c.gj, c.lj}].insert({c.gi, c.li});
  }
  PyRandom rng(0);
  vector<vector<string>> options(residues.size());
  for (size_t g = 0; g < residues.size(); ++g) { options[g] = residues[g].letterOrder; rng.shuffle(options[g]); }
  vector<size_t> parent(residues.size());
  for (size_t g = 0; g < residues.size(); ++g) parent[g] = g;
  std::function<size_t(size_t)> find = [&](size_t x) {
    while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
    return x;
  };
  for (auto [a, c2] : prefs) parent[find(a)] = find(c2);
  vector<size_t> rootOrder;
  std::map<size_t, vector<size_t>> groupMap;
  for (size_t g = 0; g < residues.size(); ++g) {
    const size_t r = find(g);
    if (!groupMap.count(r)) rootOrder.push_back(r);
    groupMap[r].push_back(g);
  }
  vector<vector<size_t>> unions;
  for (size_t r : rootOrder) unions.push_back(groupMap[r]);
  rng.shuffle(unions);
  std::map<size_t, string> assignment;
  auto countClashes = [&](size_t g, const string& l) {
    int n = 0;
    auto it = clashes.find({g, l});
    if (it == clashes.end()) return 0;
    for (const auto& [og, ol] : it->second) {
      auto a = assignment.find(og);
      if (a != assignment.end() && a->second == ol) ++n;
    }
    return n;
  };
  for (auto& group : unions) {
    rng.shuffle(group);
    if (group.size() == 1) {
      const size_t g = group[0];
      string best = options[g][0];
      int bestScore = countClashes(g, best);
      for (size_t q = 1; q < options[g].size(); ++q) {
        const int s = countClashes(g, options[g][q]);
        if (s < bestScore) { best = options[g][q]; bestScore = s; }
      }
      assignment[g] = best;
    } else {
      std::set<string> all;
      for (size_t g : group) for (const string& l : options[g]) all.insert(l);
      vector<string> candidates(all.begin(), all.end());
      rng.shuffle(candidates);
      auto score = [&](const string& l) {
        int supporters = 0, total = 0;
        for (size_t g : group) {
          if (std::find(options[g].begin(), options[g].end(), l) != options[g].end()) { ++supporters; total += countClashes(g, l); }
        }
        return std::make_pair(-supporters, total);
      };
      string best = candidates[0];
      auto bestScore = score(best);
      for (size_t q = 1; q < candidates.size(); ++q) {
        const auto s = score(candidates[q]);
        if (s < bestScore) { best = candidates[q]; bestScore = s; }
      }
      for (size_t g : group) {
        if (std::find(options[g].begin(), options[g].end(), best) != options[g].end()) assignment[g] = best;
      }
    }
  }
  int unresolved = 0;
  for (const auto& [g, l] : assignment) unresolved += countClashes(g, l);
  if (unresolved > 0) {
    refuse("No fully clash-free altloc assignment found for " + std::to_string(residues.size()) + " residues. " +
           std::to_string(unresolved / 2) + " unresolved clashes remain.");
  }
  vector<char> keep(rows.size());
  for (size_t i = 0; i < rows.size(); ++i) keep[i] = !isAlt[i];
  for (const auto& [g, l] : assignment) for (size_t i : residues[g].letters.at(l)) keep[i] = 1;
  vector<Row> out;
  for (size_t i = 0; i < rows.size(); ++i) if (keep[i]) out.push_back(rows[i]);
  return out;
}

/** `prepareFreshBlock`: the block with its `_atom_site` rewritten as upstream prepares a raw structure. */
inline cif::Block prepareFreshBlock(const cif::Block& block, const vector<cif::Block>& ccdBlocks) {
  if (!block.count("atom_site")) refuse("CIF block does not contain _atom_site category");
  cif::requireCoordinates(block);
  validateLabelSeqIds(block);
  Lookup lookup;
  for (const cif::Block& b : ccdBlocks) lookup.add(b);
  lookup.add(block);
  lookup.addTypes(block);
  for (const cif::Block& b : ccdBlocks) lookup.addTypes(b);

  auto site = [&](const char* k) { return col(block, "atom_site", k); };
  const vector<string>* label = site("label_atom_id");
  const vector<string>* authAtom = site("auth_atom_id");
  const size_t nRows = label ? label->size() : (authAtom ? authAtom->size() : 0);
  const vector<string>* models = site("pdbx_PDB_model_num");
  const vector<string>* colGroup = site("group_PDB");
  const vector<string>* colElem = site("type_symbol");
  const vector<string>* colAlt = site("label_alt_id");
  const vector<string>* colLabelComp = site("label_comp_id");
  const vector<string>* colAuthComp = site("auth_comp_id");
  const vector<string>* colLabelAsym = site("label_asym_id");
  const vector<string>* colAuthAsym = site("auth_asym_id");
  const vector<string>* colEnt = site("label_entity_id");
  const vector<string>* colLabelSeq = site("label_seq_id");
  const vector<string>* colAuthSeq = site("auth_seq_id");
  const vector<string>* colX = site("Cartn_x");
  const vector<string>* colY = site("Cartn_y");
  const vector<string>* colZ = site("Cartn_z");
  const vector<string>* colOcc = site("occupancy");
  const vector<string>* colB = site("B_iso_or_equiv");
  const vector<string>* colCharge = site("pdbx_formal_charge");
  static const string S_ATOM = "ATOM", S_C = "C", S_EMPTY, S_DOT = ".", S_A = "A", S_Q = "?", S_1 = "1";
  auto atOr = [](const vector<string>* v, size_t r, const string& fb) -> const string& {
    return v && r < v->size() ? (*v)[r] : fb;
  };
  const string firstModel = models && !models->empty() ? (*models)[0] : S_EMPTY;
  const bool filterModel = models && !models->empty();
  vector<Row> rows;
  rows.reserve(nRows);
  for (size_t r = 0; r < nRows; ++r) {
    if (filterModel && atOr(models, r, S_EMPTY) != firstModel) continue;
    Row w;
    w.group = atOr(colGroup, r, S_ATOM);
    const string& rawEl = atOr(colElem, r, S_C);
    w.element = rawEl;
    for (char& c : w.element) if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
    const string& la = atOr(label, r, S_EMPTY);
    w.atom = !la.empty() ? la : atOr(authAtom, r, S_EMPTY);
    w.alt = atOr(colAlt, r, S_DOT);
    const string& lc = atOr(colLabelComp, r, S_EMPTY);
    w.comp = !lc.empty() ? lc : atOr(colAuthComp, r, S_EMPTY);
    const string& lch = atOr(colLabelAsym, r, S_EMPTY);
    w.chain = !lch.empty() ? lch : atOr(colAuthAsym, r, S_A);
    w.entity = atOr(colEnt, r, S_Q);
    const string& seqText = atOr(colLabelSeq, r, S_DOT);
    w.auth = atOr(colAuthSeq, r, S_Q);
    w.labelled = !unsetValue(seqText);
    const string& seqSrc = w.labelled ? seqText : w.auth;
    w.seq = cif::safeInt(seqSrc, 0);
    const vector<string>* xyzCols[3] = {colX, colY, colZ};
    auto fastStrtod = [](const string& s) -> double {
      const char* p = s.data();
      const char* end = p + s.size();
      while (p < end && (*p == ' ' || *p == '\t')) ++p;
      bool neg = false;
      if (p < end && (*p == '-' || *p == '+')) { neg = (*p == '-'); ++p; }
      unsigned long long mant = 0;
      int digits = 0, frac = 0;
      bool seenDot = false;
      const char* q = p;
      while (q < end) {
        const char c = *q;
        if (c >= '0' && c <= '9') {
          if (digits < 18) { mant = mant * 10 + (unsigned long long)(c - '0'); ++digits; if (seenDot) ++frac; }
          else break;
          ++q;
        } else if (c == '.' && !seenDot) { seenDot = true; ++q; }
        else break;
      }
      if (digits > 0 && digits <= 15 && q == end && frac <= 22) {
        static constexpr double pow10[23] = {
            1e0,1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9,1e10,1e11,1e12,1e13,1e14,1e15,1e16,1e17,1e18,1e19,1e20,1e21,1e22
        };
        const double v = (frac == 0) ? (double)mant : ((double)mant / pow10[frac]);
        return neg ? -v : v;
      }
      return strtod(s.c_str(), nullptr);
    };
    for (int c = 0; c < 3; ++c) {
      const string& v = atOr(xyzCols[c], r, S_Q);
      w.xyz[c] = unsetValue(v) ? NAN : fastStrtod(v);
    }
    w.occupancy = atOr(colOcc, r, S_1);
    w.b = atOr(colB, r, S_Q);
    w.charge = atOr(colCharge, r, S_Q);
    rows.push_back(std::move(w));
  }
  if (colAlt) rows = selectAltlocsClashAware(rows, block, lookup);
  {
    size_t write = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
      // Hydrogens stay until the link products are built (links.h), which count them.
      if (rows[i].comp == "HOH" || rows[i].comp == "DOD") continue;
      if (write != i) rows[write] = std::move(rows[i]);
      ++write;
    }
    rows.resize(write);
  }

  std::unordered_map<string, string> entityPolyType, entityType;
  if (const vector<string>* ids = col(block, "entity_poly", "entity_id")) {
    const vector<string>* pt = col(block, "entity_poly", "type");
    for (size_t r = 0; r < ids->size(); ++r) entityPolyType[(*ids)[r]] = lowerOf(cell(pt, r));
  }
  if (const vector<string>* ids = col(block, "entity", "id")) {
    const vector<string>* et = col(block, "entity", "type");
    for (size_t r = 0; r < ids->size(); ++r) {
      string t = lowerOf(cell(et, r));
      while (!t.empty() && isspace((unsigned char)t.back())) t.pop_back();
      while (!t.empty() && isspace((unsigned char)t.front())) t.erase(t.begin());
      entityType[(*ids)[r]] = std::move(t);
    }
  }
  vector<string> chainOrder;
  std::unordered_map<string, vector<size_t>> chainRowIdx;
  string prevCh;
  vector<size_t>* curChVec = nullptr;
  for (size_t i = 0; i < rows.size(); ++i) {
    const string& ch = rows[i].chain;
    if (!curChVec || ch != prevCh) {
      prevCh = ch;
      auto [it, ins] = chainRowIdx.try_emplace(ch);
      if (ins) chainOrder.push_back(ch);
      curChVec = &it->second;
    }
    curChVec->push_back(i);
  }
  struct Mon { int num; string mon; };
  std::unordered_map<string, vector<Mon>> polySeq;
  if (const vector<string>* ents = col(block, "entity_poly_seq", "entity_id")) {
    const vector<string>* nums = col(block, "entity_poly_seq", "num");
    const vector<string>* mons = col(block, "entity_poly_seq", "mon_id");
    for (size_t k = 0; k < ents->size(); ++k) {
      polySeq[(*ents)[k]].push_back({cif::safeInt(atOr(nums, k, S_EMPTY), 0),
                                     atOr(mons, k, S_EMPTY)});
    }
  }

  // `String(x)` of a parsed coordinate: the shortest text that reads back as the same double.
  // Stream directly into the 21 output _atom_site columns (eliminates intermediate 535k-string Out vector).
  // When crystallization aids are present (rare), compact the columns in place after union-find filtering.
  auto fmtCoord = [](double x) -> string {
    if (!std::isfinite(x)) return S_Q;
    return lf::toCharsShortest(x);
  };
  const size_t estOut = rows.size() * 3 + 16;
  std::map<string, vector<string>> as;
  auto makeCol = [&](const char* name) -> vector<string>& {
    auto& v = as[name];
    v.reserve(estOut);
    return v;
  };
  auto& cGroup = makeCol("group_PDB");
  auto& cId = makeCol("id");
  auto& cType = makeCol("type_symbol");
  auto& cLAtom = makeCol("label_atom_id");
  auto& cLAlt = makeCol("label_alt_id");
  auto& cLComp = makeCol("label_comp_id");
  auto& cLAsym = makeCol("label_asym_id");
  auto& cLEnt = makeCol("label_entity_id");
  auto& cLSeq = makeCol("label_seq_id");
  auto& cIns = makeCol("pdbx_PDB_ins_code");
  auto& cX = makeCol("Cartn_x");
  auto& cY = makeCol("Cartn_y");
  auto& cZ = makeCol("Cartn_z");
  auto& cOcc = makeCol("occupancy");
  auto& cB = makeCol("B_iso_or_equiv");
  auto& cChg = makeCol("pdbx_formal_charge");
  auto& cASeq = makeCol("auth_seq_id");
  auto& cAComp = makeCol("auth_comp_id");
  auto& cAAsym = makeCol("auth_asym_id");
  auto& cAAtom = makeCol("auth_atom_id");
  auto& cModel = makeCol("pdbx_PDB_model_num");
  vector<int> outSeqVec;
  outSeqVec.reserve(estOut);
  vector<uint8_t> outIsPoly;
  outIsPoly.reserve(estOut);

  static const std::unordered_set<std::string_view> aids(tables::CRYSTALLIZATION_AIDS.begin(), tables::CRYSTALLIZATION_AIDS.end());
  bool anyAid = false;
  char numBuf[32];

  struct Residue { int seq; string comp, auth, group; vector<size_t> atomIdx; };
  vector<const Row*> slotRow;
  vector<const Row*> extra;
  for (const string& chain : chainOrder) {
    const vector<size_t>& list = chainRowIdx[chain];
    const string& entity = rows[list[0]].entity;
    const auto etIt = entityType.find(entity);
    const bool isPolymer = entityPolyType.count(entity) || (etIt != entityType.end() && etIt->second == "polymer") ||
                           (etIt == entityType.end() && rows[list[0]].labelled);
    vector<Residue> residues;
    residues.reserve(list.size() / 6 + 4);
    for (const size_t ri : list) {
      const Row& w = rows[ri];
      if (!residues.empty() && residues.back().seq == w.seq && residues.back().comp == w.comp) residues.back().atomIdx.push_back(ri);
      else {
        residues.push_back({w.seq, w.comp, w.auth, w.group, {}});
        residues.back().atomIdx.push_back(ri);
      }
    }
    struct Entry { const Residue* res; int num; string mon; };
    vector<Entry> sequence;
    sequence.reserve(residues.size());
    for (const Residue& r : residues) sequence.push_back({&r, r.seq, string()});
    auto psIt = isPolymer ? polySeq.find(entity) : polySeq.end();
    if (psIt != polySeq.end()) {
      std::unordered_set<int> have;
      have.reserve(residues.size() * 2 + 4);
      for (const Residue& r : residues) have.insert(r.seq);
      vector<Entry> missing;
      for (const Mon& m : psIt->second) if (!have.count(m.num)) missing.push_back({nullptr, m.num, m.mon});
      if (!missing.empty()) {
        sequence.insert(sequence.end(), missing.begin(), missing.end());
        std::stable_sort(sequence.begin(), sequence.end(), [](const Entry& a, const Entry& c) { return a.num < c.num; });
      }
    }
    static const string S_ZERO = "0", S_S = "S";
    for (size_t k = 0; k < sequence.size(); ++k) {
      const Residue* res = sequence[k].res;
      const bool isMse = res && res->comp == "MSE";
      const string comp = (res ? res->comp : sequence[k].mon) == "MSE" ? string("MET") : (res ? res->comp : sequence[k].mon);
      if (!anyAid && aids.count(comp)) anyAid = true;
      const Lookup::FastTemplate* tmpl = lookup.findFast(comp);
      const bool hasPrev = isPolymer && k > 0;
      const bool hasNext = isPolymer && k + 1 < sequence.size();
      // A leaving atom at a polymer bond (an OXT, an OP3, the H2 they take with them) is added like
      // any other and leaves with the bond, when links.h builds it.
      const int resId = res ? res->seq : sequence[k].num;
      const string auth = res ? res->auth : std::to_string(sequence[k].num);
      const string& group = res ? (isMse ? S_ATOM : res->group) : S_ATOM;
      const int outSeq = isPolymer ? resId : -1;
      string outSeqStr;
      if (!isPolymer) {
        outSeqStr = S_DOT;
      } else {
        auto [sp, sec] = std::to_chars(numBuf, numBuf + sizeof numBuf, outSeq);
        (void)sec;
        outSeqStr.assign(numBuf, (size_t)(sp - numBuf));
      }
      auto emit = [&](const string& atom, const string& element, const double* xyz, bool hasCoords,
                      const string& occ, const string& b, const string& charge) {
        cGroup.push_back(group);
        cType.push_back(element);
        cLAtom.push_back(atom);
        cLAlt.push_back(S_DOT);
        cLComp.push_back(comp);
        cLAsym.push_back(chain);
        cLEnt.push_back(entity);
        cLSeq.push_back(outSeqStr);
        cIns.push_back(S_Q);
        if (hasCoords) {
          cX.push_back(fmtCoord(xyz[0]));
          cY.push_back(fmtCoord(xyz[1]));
          cZ.push_back(fmtCoord(xyz[2]));
        } else {
          cX.push_back(S_Q);
          cY.push_back(S_Q);
          cZ.push_back(S_Q);
        }
        cOcc.push_back(occ);
        cB.push_back(b);
        cChg.push_back(charge);
        cASeq.push_back(auth);
        cAComp.push_back(comp);
        cAAsym.push_back(chain);
        cAAtom.push_back(atom);
        cModel.push_back(S_1);
        outSeqVec.push_back(outSeq);
        outIsPoly.push_back(isPolymer ? 1 : 0);
      };
      if (res && (hasPrev || hasNext)) {
        for (const size_t ri : res->atomIdx) {
          const Row& a = rows[ri];
          if (a.element == "X") {
            refuse("Unresolved link valence at " + chain + "/" + std::to_string(res->seq) + "/" + res->comp + "/" + a.atom +
                   " (element=X, charge=0): a raw structure cannot carry an atom of no element inside a polymer - load an "
                   "annotated CIF with input_as_annotated_cif: true");
          }
        }
      }
      if (!tmpl) {
        if (!res) continue;
        for (const size_t ri : res->atomIdx) {
          const Row& a = rows[ri];
          emit(a.atom, a.element, a.xyz, true, a.occupancy, a.b, unsetValue(a.charge) ? S_ZERO : a.charge);
        }
        continue;
      }
      const size_t nT = tmpl->atoms.size();
      slotRow.assign(nT, nullptr);
      extra.clear();
      if (res) {
        for (const size_t ri : res->atomIdx) {
          const Row& a = rows[ri];
          static const string S_SD = "SD";
          const string& name = (isMse && a.atom == "SE") ? S_SD : a.atom;
          int idx = -1;
          auto itN = tmpl->byName.find(name);
          if (itN != tmpl->byName.end()) idx = itN->second;
          else {
            auto itA = tmpl->byAlt.find(name);
            if (itA != tmpl->byAlt.end()) idx = itA->second;
          }
          if (idx >= 0) { if (!slotRow[(size_t)idx]) slotRow[(size_t)idx] = &a; }
          else extra.push_back(&a);
        }
      }
      for (size_t ti = 0; ti < nT; ++ti) {
        const TAtom& t = tmpl->atoms[ti];
        const Row* hit = slotRow[ti];
        if (hit) {
          const string& el = (isMse && hit->atom == "SE") ? S_S : hit->element;
          emit(t.name, el, hit->xyz, true, hit->occupancy, hit->b, tmpl->chargeStr[ti]);
        } else {
          emit(t.name, t.element, nullptr, false, S_ZERO, S_Q, tmpl->chargeStr[ti]);
        }
      }
      for (const Row* a : extra) {
        emit(a->atom, a->element, a->xyz, true, a->occupancy, a->b, unsetValue(a->charge) ? S_ZERO : a->charge);
      }
    }
  }

  // Crystallization aids go, unless covalently joined to something that stays.
  size_t np = outSeqVec.size();
  if (anyAid) {
    auto resKey = [&](size_t idx) {
      const int sq = outSeqVec[idx];
      return cLAsym[idx] + '\x00' + std::to_string(!outIsPoly[idx] ? (int)strtol(cASeq[idx].c_str(), nullptr, 10) : sq);
    };
    std::map<string, string> parentOf;
    std::function<string(string)> find = [&](string x) { while (parentOf[x] != x) x = parentOf[x]; return x; };
    for (size_t idx = 0; idx < np; ++idx) { const string rk = resKey(idx); parentOf[rk] = rk; }
    if (const vector<string>* types = col(block, "struct_conn", "conn_type_id")) {
      for (size_t k = 0; k < types->size(); ++k) {
        if (lowerOf((*types)[k]) != "covale") continue;
        auto key = [&](int p) {
          const string pre = "ptnr" + std::to_string(p);
          string s = cell(col(block, "struct_conn", pre + "_label_seq_id"), k);
          if (s == ".") s = cell(col(block, "struct_conn", pre + "_auth_seq_id"), k);
          return cell(col(block, "struct_conn", pre + "_label_asym_id"), k) + '\x00' +
                 std::to_string((int)strtol(s.c_str(), nullptr, 10));
        };
        const string a = key(1), c = key(2);
        if (parentOf.count(a) && parentOf.count(c)) parentOf[find(a)] = find(c);
      }
    }
    std::set<string> keepRoot;
    for (size_t idx = 0; idx < np; ++idx) if (!aids.count(cLComp[idx])) keepRoot.insert(find(resKey(idx)));
    vector<uint8_t> keepRow(np, 0);
    size_t keptCount = 0;
    for (size_t idx = 0; idx < np; ++idx) {
      if (!aids.count(cLComp[idx]) || keepRoot.count(find(resKey(idx)))) { keepRow[idx] = 1; ++keptCount; }
    }
    if (keptCount < np) {
      for (auto& [colName, vec] : as) {
        if (colName == "id") continue;
        size_t w = 0;
        for (size_t idx = 0; idx < np; ++idx) {
          if (keepRow[idx]) { if (w != idx) vec[w] = std::move(vec[idx]); ++w; }
        }
        vec.resize(w);
      }
      np = keptCount;
    }
  }

  cId.resize(np);
  for (size_t k = 0; k < np; ++k) {
    auto [ip, iec] = std::to_chars(numBuf, numBuf + sizeof numBuf, k + 1);
    (void)iec;
    cId[k].assign(numBuf, (size_t)(ip - numBuf));
  }
  if (np == 0) as.clear();
  cif::Block result;
  for (const auto& [k, v] : block) if (k != "atom_site") result.emplace(k, v);
  result["atom_site"] = std::move(as);
  return result;
}

/**
 * `ccdBlocksForRawStructure` (ccd.js): every dictionary entry preparing this structure needs - each
 * component outside the generated templates that is not water - from a local CCD when one is
 * given (`--ccd=`), else from RCSB through the shared cache (cpp/featurise/ccd.h). A component
 * that cannot be had is a refusal, never a structure prepared without it.
 */
inline vector<cif::Block> ccdBlocksForRawBlock(const cif::Block& b, const string& ccdFile) {
  // Check structures before fetching components. A bare list of component IDs is also
  // accepted here for dictionary lookup and has no atom rows to prepare.
  if (col(b, "atom_site", "label_atom_id") || col(b, "atom_site", "auth_atom_id"))
    cif::requireCoordinates(b);
  const vector<string>* names = col(b, "atom_site", "label_comp_id");
  if (!names) names = col(b, "atom_site", "auth_comp_id");
  std::set<string> ids;
  for (size_t i = 0; names && i < names->size(); ++i) {
    const string& n = (*names)[i];
    if (n.empty() || tables::CCD_TEMPLATES.count(n)) continue;
    if (std::find(tables::WATER_LIKE_CCDS.begin(), tables::WATER_LIKE_CCDS.end(), n) != tables::WATER_LIKE_CCDS.end()) continue;
    bool ok = n.size() <= 5;
    for (const char c : n) ok = ok && isalnum((unsigned char)c);
    if (ok) ids.insert(n);
  }
  vector<cif::Block> blocks;
  vector<string> failed;
  for (const string& id : ids) {
    try {
      cif::Block entry = cif::parseBlock(ccdFile.empty() ? lf::ccdText(id) : lf::ccdFileText(ccdFile, id));
      if (!entry.count("chem_comp_atom")) throw std::runtime_error("no _chem_comp_atom");
      blocks.push_back(std::move(entry));
    } catch (const std::exception&) {
      failed.push_back(id);
    }
  }
  if (!failed.empty()) {
    string list;
    for (const string& f : failed) list += (list.empty() ? "" : ", ") + f;
    refuse(string("could not fetch the Chemical Component Dictionary entr") + (failed.size() == 1 ? "y" : "ies") +
           " for " + list + " from RCSB, which preparing this structure needs");
  }
  return blocks;
}

inline vector<cif::Block> ccdBlocksForRawStructure(const string& text, const string& ccdFile) {
  return ccdBlocksForRawBlock(bcif::parseStructure(text), ccdFile);
}

}  // namespace ref_fresh
}  // namespace rfd4p

namespace {

using std::string;
using std::vector;
namespace cif = rfd4p::cif;
namespace fresh = rfd4p::fresh;
namespace ref = rfd4p::ref_fresh;

int gChecks = 0;

void require(bool cond, const string& msg) {
  ++gChecks;
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg.c_str());
    std::exit(1);
  }
}

struct Rng64 {
  uint64_t s;
  explicit Rng64(uint64_t seed) : s(seed) {}
  uint64_t next() {
    s += 0x9e3779b97f4a7c15ULL;
    uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double uniform(double lo, double hi) {
    const double u = (double)(next() >> 11) * (1.0 / 9007199254740992.0);
    return lo + u * (hi - lo);
  }
  int randint(int lo, int hi) {
    return lo + (int)(next() % (uint64_t)(hi - lo + 1));
  }
};

ref::Row toRefRow(const fresh::Row& r) {
  ref::Row o;
  o.group = r.group;
  o.element = r.element;
  o.atom = r.atom;
  o.alt = r.alt;
  o.comp = r.comp;
  o.chain = r.chain;
  o.entity = r.entity;
  o.auth = r.auth;
  o.occupancy = r.occupancy;
  o.b = r.b;
  o.charge = r.charge;
  o.seq = r.seq;
  o.labelled = r.labelled;
  o.xyz[0] = r.xyz[0];
  o.xyz[1] = r.xyz[1];
  o.xyz[2] = r.xyz[2];
  return o;
}

vector<ref::Row> toRefRows(const vector<fresh::Row>& rows) {
  vector<ref::Row> out;
  out.reserve(rows.size());
  for (const auto& r : rows) out.push_back(toRefRow(r));
  return out;
}

bool doubleBitEqual(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  uint64_t ua = 0, ub = 0;
  std::memcpy(&ua, &a, 8);
  std::memcpy(&ub, &b, 8);
  return ua == ub;
}

void assertRowsEqual(const vector<ref::Row>& expected, const vector<fresh::Row>& actual, const string& tag) {
  require(expected.size() == actual.size(),
          tag + ": row count mismatch expected=" + std::to_string(expected.size()) +
              " actual=" + std::to_string(actual.size()));
  for (size_t i = 0; i < expected.size(); ++i) {
    const auto& e = expected[i];
    const auto& a = actual[i];
    const bool same = e.group == a.group && e.element == a.element && e.atom == a.atom &&
                      e.alt == a.alt && e.comp == a.comp && e.chain == a.chain &&
                      e.entity == a.entity && e.auth == a.auth && e.occupancy == a.occupancy &&
                      e.b == a.b && e.charge == a.charge && e.seq == a.seq &&
                      e.labelled == a.labelled && doubleBitEqual(e.xyz[0], a.xyz[0]) &&
                      doubleBitEqual(e.xyz[1], a.xyz[1]) && doubleBitEqual(e.xyz[2], a.xyz[2]);
    require(same, tag + ": row mismatch at idx=" + std::to_string(i));
  }
}

void assertBlocksEqual(const cif::Block& expected, const cif::Block& actual, const string& tag) {
  require(expected.size() == actual.size(),
          tag + ": block category count mismatch expected=" + std::to_string(expected.size()) +
              " actual=" + std::to_string(actual.size()));
  for (const auto& [cat, eCols] : expected) {
    auto it = actual.find(cat);
    require(it != actual.end(), tag + ": missing category " + cat);
    const auto& aCols = it->second;
    require(eCols.size() == aCols.size(),
            tag + ": category " + cat + " col count mismatch expected=" + std::to_string(eCols.size()) +
                " actual=" + std::to_string(aCols.size()));
    for (const auto& [colName, eVec] : eCols) {
      auto cit = aCols.find(colName);
      require(cit != aCols.end(), tag + ": missing col " + cat + "." + colName);
      const auto& aVec = cit->second;
      require(eVec.size() == aVec.size(),
              tag + ": col " + cat + "." + colName + " size mismatch expected=" +
                  std::to_string(eVec.size()) + " actual=" + std::to_string(aVec.size()));
      for (size_t i = 0; i < eVec.size(); ++i) {
        if (eVec[i] != aVec[i]) {
          require(false, tag + ": mismatch at " + cat + "." + colName + "[" + std::to_string(i) +
                             "] expected='" + eVec[i] + "' actual='" + aVec[i] + "'");
        }
      }
    }
  }
}

void verifyPrepareParity(const cif::Block& blk, const vector<cif::Block>& ccds, const string& tag) {
  bool refThrew = false, optThrew = false;
  string refMsg, optMsg;
  cif::Block refOut, optOut;
  try {
    refOut = ref::prepareFreshBlock(blk, ccds);
  } catch (const std::exception& e) {
    refThrew = true;
    refMsg = e.what();
  }
  try {
    optOut = fresh::prepareFreshBlock(blk, ccds);
  } catch (const std::exception& e) {
    optThrew = true;
    optMsg = e.what();
  }
  require(refThrew == optThrew,
          tag + ": throw mismatch refThrew=" + std::to_string(refThrew) + " ('" + refMsg +
              "') optThrew=" + std::to_string(optThrew) + " ('" + optMsg + "')");
  if (refThrew) {
    require(refMsg == optMsg, tag + ": exception message mismatch ref='" + refMsg + "' opt='" + optMsg + "'");
  } else {
    assertBlocksEqual(refOut, optOut, tag);
  }
}

void verifyAltlocParity(const vector<fresh::Row>& rows, const cif::Block& blk, const vector<cif::Block>& ccds, const string& tag) {
  ref::Lookup rL;
  fresh::Lookup oL;
  for (const auto& c : ccds) { rL.add(c); oL.add(c); }
  rL.add(blk); oL.add(blk);
  rL.addTypes(blk); oL.addTypes(blk);
  for (const auto& c : ccds) { rL.addTypes(c); oL.addTypes(c); }

  const vector<ref::Row> refIn = toRefRows(rows);
  bool refThrew = false, optThrew = false;
  string refMsg, optMsg;
  vector<ref::Row> refOut;
  vector<fresh::Row> optOut;
  try {
    refOut = ref::selectAltlocsClashAware(refIn, blk, rL);
  } catch (const std::exception& e) {
    refThrew = true;
    refMsg = e.what();
  }
  try {
    optOut = fresh::selectAltlocsClashAware(rows, blk, oL);
  } catch (const std::exception& e) {
    optThrew = true;
    optMsg = e.what();
  }
  require(refThrew == optThrew,
          tag + ": altloc throw mismatch refThrew=" + std::to_string(refThrew) + " ('" + refMsg +
              "') optThrew=" + std::to_string(optThrew) + " ('" + optMsg + "')");
  if (refThrew) {
    require(refMsg == optMsg, tag + ": altloc msg mismatch ref='" + refMsg + "' opt='" + optMsg + "'");
  } else {
    assertRowsEqual(refOut, optOut, tag);
  }
}

fresh::Row makeRow(const string& chain, int seq, const string& comp, const string& atom,
                   const string& elem, const string& alt, double x, double y, double z,
                   const string& entity = "1", bool labelled = true) {
  fresh::Row r;
  r.group = labelled ? "ATOM" : "HETATM";
  r.element = elem;
  r.atom = atom;
  r.alt = alt;
  r.comp = comp;
  r.chain = chain;
  r.entity = entity;
  r.auth = std::to_string(seq);
  r.occupancy = "1.00";
  r.b = "20.0";
  r.charge = "0";
  r.seq = seq;
  r.labelled = labelled;
  r.xyz[0] = x;
  r.xyz[1] = y;
  r.xyz[2] = z;
  return r;
}

struct BlockBuilder {
  cif::Block b;
  void addEntity(const string& id, const string& type) {
    b["entity"]["id"].push_back(id);
    b["entity"]["type"].push_back(type);
  }
  void addEntityPoly(const string& id, const string& type) {
    b["entity_poly"]["entity_id"].push_back(id);
    b["entity_poly"]["type"].push_back(type);
  }
  void addPolySeq(const string& ent, int num, const string& mon) {
    b["entity_poly_seq"]["entity_id"].push_back(ent);
    b["entity_poly_seq"]["num"].push_back(std::to_string(num));
    b["entity_poly_seq"]["mon_id"].push_back(mon);
  }
  void addAtom(const string& group, const string& elem, const string& atom, const string& alt,
               const string& comp, const string& chain, const string& ent, const string& lseq,
               const string& aseq, const string& x, const string& y, const string& z,
               const string& occ = "1.00", const string& bf = "20.0", const string& chg = "?",
               const string& model = "1") {
    auto& as = b["atom_site"];
    as["group_PDB"].push_back(group);
    as["id"].push_back(std::to_string(as["group_PDB"].size()));
    as["type_symbol"].push_back(elem);
    as["label_atom_id"].push_back(atom);
    as["label_alt_id"].push_back(alt);
    as["label_comp_id"].push_back(comp);
    as["label_asym_id"].push_back(chain);
    as["label_entity_id"].push_back(ent);
    as["label_seq_id"].push_back(lseq);
    as["auth_seq_id"].push_back(aseq);
    as["Cartn_x"].push_back(x);
    as["Cartn_y"].push_back(y);
    as["Cartn_z"].push_back(z);
    as["occupancy"].push_back(occ);
    as["B_iso_or_equiv"].push_back(bf);
    as["pdbx_formal_charge"].push_back(chg);
    as["pdbx_PDB_model_num"].push_back(model);
  }
  void addConn(const string& type, const string& c1, const string& ls1, const string& as1, const string& a1,
               const string& c2, const string& ls2, const string& as2, const string& a2) {
    auto& sc = b["struct_conn"];
    sc["conn_type_id"].push_back(type);
    sc["ptnr1_label_asym_id"].push_back(c1);
    sc["ptnr1_label_seq_id"].push_back(ls1);
    sc["ptnr1_auth_seq_id"].push_back(as1);
    sc["ptnr1_label_atom_id"].push_back(a1);
    sc["ptnr2_label_asym_id"].push_back(c2);
    sc["ptnr2_label_seq_id"].push_back(ls2);
    sc["ptnr2_auth_seq_id"].push_back(as2);
    sc["ptnr2_label_atom_id"].push_back(a2);
  }
};

string fmtD(double x) {
  if (std::isnan(x)) return "?";
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.4f", x);
  return string(buf);
}

cif::Block makeCustomCcd(const string& compId, int nAtoms, const string& type = "NON-POLYMER") {
  cif::Block c;
  c["chem_comp"]["id"] = {compId};
  c["chem_comp"]["type"] = {type};
  for (int i = 0; i < nAtoms; ++i) {
    c["chem_comp_atom"]["comp_id"].push_back(compId);
    c["chem_comp_atom"]["atom_id"].push_back("C" + std::to_string(i + 1));
    c["chem_comp_atom"]["alt_atom_id"].push_back("X" + std::to_string(i + 1));
    c["chem_comp_atom"]["type_symbol"].push_back(i % 4 == 0 ? "O" : "C");
    c["chem_comp_atom"]["charge"].push_back(i == 0 ? "1" : "0");
    c["chem_comp_atom"]["pdbx_leaving_atom_flag"].push_back("N");
  }
  return c;
}

// Generate a realistic multi-chain raw CIF block with altlocs, MSE, missing residues, waters,
// crystallization aids (both covalently chained and unbonded), and struct_conn bonds.
cif::Block makeComplexBlock(int nPolyRes, int nAltRes, int nChainedAids, int nFreeAids, uint64_t seed) {
  static const char* kAA[20] = {
      "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
      "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"};
  Rng64 rng(seed);
  BlockBuilder bb;
  bb.addEntity("1", "polymer");
  bb.addEntity("2", "polymer");
  bb.addEntity("3", "non-polymer");
  bb.addEntity("4", "water");
  bb.addEntityPoly("1", "polypeptide(L)");
  bb.addEntityPoly("2", "polypeptide(L)");

  const int half = std::max(1, nPolyRes / 2);
  const int altStartA = 1;
  const int altEndA = std::min(half, nAltRes);

  auto emitPolyChain = [&](const string& ch, const string& ent, int count, double zOff, bool withAlts) {
    for (int r = 1; r <= count; ++r) {
      const string comp = (r % 37 == 0) ? string("MSE") : string(kAA[((uint64_t)r + seed) % 20]);
      bb.addPolySeq(ent, r, comp == "MSE" ? "MET" : comp);
      if (r % 53 == 0 && r > 2 && r < count - 1) continue;  // unmodeled residue gap
      const double t = (double)r * 0.55;
      const double cx = std::cos(t) * 8.0 + (r / 40) * 9.5;
      const double cy = std::sin(t) * 8.0 + ((r % 40) * 0.85);
      const double cz = zOff + std::sin(t * 0.3) * 4.0;
      const string seqS = std::to_string(r);
      const bool isAlt = withAlts && r >= altStartA && r <= altEndA;
      if (!isAlt) {
        bb.addAtom(comp == "MSE" ? "HETATM" : "ATOM", "N", "N", ".", comp, ch, ent, seqS, seqS,
                   fmtD(cx - 1.2), fmtD(cy), fmtD(cz));
        bb.addAtom(comp == "MSE" ? "HETATM" : "ATOM", "C", "CA", ".", comp, ch, ent, seqS, seqS,
                   fmtD(cx), fmtD(cy), fmtD(cz));
        bb.addAtom(comp == "MSE" ? "HETATM" : "ATOM", "C", "C", ".", comp, ch, ent, seqS, seqS,
                   fmtD(cx + 1.3), fmtD(cy + 0.5), fmtD(cz));
        bb.addAtom(comp == "MSE" ? "HETATM" : "ATOM", "O", "O", ".", comp, ch, ent, seqS, seqS,
                   fmtD(cx + 1.8), fmtD(cy + 1.6), fmtD(cz));
        if (comp == "MSE") {
          bb.addAtom("HETATM", "SE", "SE", ".", comp, ch, ent, seqS, seqS,
                     fmtD(cx + 0.4), fmtD(cy - 1.8), fmtD(cz + 1.2));
        } else if (comp != "GLY") {
          bb.addAtom("ATOM", "C", "CB", ".", comp, ch, ent, seqS, seqS,
                     fmtD(cx + 0.2), fmtD(cy - 1.4), fmtD(cz + 0.7));
        }
      } else {
        const int nConf = (r % 5 == 0) ? 3 : 2;
        static const char* kAlt[3] = {"A", "B", "C"};
        // Mix fixed backbone + altloc sidechain / full altloc
        bb.addAtom("ATOM", "N", "N", ".", comp, ch, ent, seqS, seqS,
                   fmtD(cx - 1.2), fmtD(cy), fmtD(cz));
        for (int a = 0; a < nConf; ++a) {
          const double jitter = (a - 0.5) * 0.6;
          bb.addAtom("ATOM", "C", "CA", kAlt[a], comp, ch, ent, seqS, seqS,
                     fmtD(cx + jitter), fmtD(cy + jitter * 0.5), fmtD(cz));
          bb.addAtom("ATOM", "C", "C", kAlt[a], comp, ch, ent, seqS, seqS,
                     fmtD(cx + 1.3 + jitter), fmtD(cy + 0.5), fmtD(cz + jitter * 0.3));
          bb.addAtom("ATOM", "O", "O", kAlt[a], comp, ch, ent, seqS, seqS,
                     fmtD(cx + 1.8 + jitter), fmtD(cy + 1.6), fmtD(cz - jitter * 0.3));
          if (comp != "GLY") {
            bb.addAtom("ATOM", "C", "CB", kAlt[a], comp, ch, ent, seqS, seqS,
                       fmtD(cx + 0.2 + jitter), fmtD(cy - 1.4 + jitter), fmtD(cz + 0.7));
          }
        }
      }
    }
  };

  emitPolyChain("A", "1", half, 0.0, true);
  if (nPolyRes > half) emitPolyChain("B", "2", nPolyRes - half, 12.0, nAltRes > half);

  // Add covalently chained crystallization aids: A/1 -> C/1 -> C/2 -> ... -> C/nChainedAids
  static const char* kAids[4] = {"GOL", "SO4", "EDO", "PEG"};
  for (int i = 1; i <= nChainedAids; ++i) {
    const string ch = "C";
    const string aseq = std::to_string(i);
    const string comp = kAids[i % 4];
    bb.addAtom("HETATM", "C", "C1", ".", comp, ch, "3", ".", aseq,
               fmtD(50.0 + i * 2.0), fmtD(0.0), fmtD(0.0));
    bb.addAtom("HETATM", "O", "O1", ".", comp, ch, "3", ".", aseq,
               fmtD(50.0 + i * 2.0 + 1.2), fmtD(0.5), fmtD(0.0));
    if (i == 1) {
      bb.addConn("covale", "A", "1", "1", "CA", ch, ".", "1", "C1");
    } else {
      bb.addConn((i % 7 == 0) ? "COVALE" : "covale",
                 ch, ".", std::to_string(i - 1), "O1",
                 ch, ".", aseq, "C1");
    }
  }

  // Add unbonded crystallization aids (some chained to each other, none to non-aids)
  for (int i = 1; i <= nFreeAids; ++i) {
    const string ch = "D";
    const string aseq = std::to_string(i);
    const string comp = kAids[(i + 1) % 4];
    bb.addAtom("HETATM", "C", "C1", ".", comp, ch, "3", ".", aseq,
               fmtD(-50.0 - i * 2.0), fmtD(rng.uniform(-5.0, 5.0)), fmtD(0.0));
    if (i > 1) {
      bb.addConn("covale", ch, ".", std::to_string(i - 1), "C1", ch, ".", aseq, "C1");
    }
  }

  // Add a few waters
  for (int w = 1; w <= std::min(20, nPolyRes / 10 + 2); ++w) {
    bb.addAtom("HETATM", "O", "O", ".", (w % 2 == 0) ? "HOH" : "DOD", "W", "4", ".", std::to_string(w),
               fmtD(rng.uniform(-10.0, 10.0)), fmtD(rng.uniform(-10.0, 10.0)), fmtD(rng.uniform(-10.0, 10.0)));
  }
  return bb.b;
}

vector<fresh::Row> makeAltlocWorkload(int nResidues, int nAtomsPerConf, int nConfs, double spacing, uint64_t seed) {
  Rng64 rng(seed);
  vector<fresh::Row> rows;
  rows.reserve((size_t)nResidues * (size_t)nAtomsPerConf * (size_t)nConfs);
  static const char* kLetters[5] = {"A", "B", "C", "D", "E"};
  static const char* kAtoms[8] = {"CA", "CB", "CG", "CD", "CE", "CZ", "OD1", "ND2"};
  for (int r = 0; r < nResidues; ++r) {
    const string ch = (r % 2 == 0) ? "A" : "B";
    const int seq = (r / 2) + 1;
    // 3D folded grid with realistic packing density so clusters of 2-15 residues form within 5 A
    const int gx = r % 10;
    const int gy = (r / 10) % 10;
    const int gz = r / 100;
    const double bx = gx * spacing + rng.uniform(-0.8, 0.8);
    const double by = gy * spacing + rng.uniform(-0.8, 0.8);
    const double bz = gz * spacing + rng.uniform(-0.8, 0.8);
    const int nc = std::max(2, std::min(nConfs, 2 + (int)(rng.next() % (uint64_t)nConfs)));
    for (int c = 0; c < nc; ++c) {
      const string alt = kLetters[(c + (r % 2)) % 5];
      for (int a = 0; a < nAtomsPerConf; ++a) {
        const double ox = rng.uniform(-1.6, 1.6);
        const double oy = rng.uniform(-1.6, 1.6);
        const double oz = rng.uniform(-1.6, 1.6);
        rows.push_back(makeRow(ch, seq, "LEU", kAtoms[a % 8], "C", alt, bx + ox, by + oy, bz + oz));
      }
    }
  }
  return rows;
}

void testEdgeCasesParity() {
  // 1. Empty / missing / all-water / 1-atom / 2-atom
  {
    cif::Block noSite;
    verifyPrepareParity(noSite, {}, "no_atom_site");

    cif::Block emptySite;
    emptySite["atom_site"]["label_atom_id"] = {};
    emptySite["atom_site"]["Cartn_x"] = {};
    emptySite["atom_site"]["Cartn_y"] = {};
    emptySite["atom_site"]["Cartn_z"] = {};
    verifyPrepareParity(emptySite, {}, "empty_atom_site");

    BlockBuilder waterOnly;
    waterOnly.addAtom("HETATM", "O", "O", ".", "HOH", "W", "1", ".", "1", "0", "0", "0");
    waterOnly.addAtom("HETATM", "O", "O", ".", "DOD", "W", "1", ".", "2", "3", "0", "0");
    verifyPrepareParity(waterOnly.b, {}, "water_only");

    BlockBuilder oneAtom;
    oneAtom.addEntity("1", "polymer");
    oneAtom.addAtom("ATOM", "C", "CA", ".", "GLY", "A", "1", "1", "1", "1.25", "-2.5", "0.0");
    verifyPrepareParity(oneAtom.b, {}, "one_atom");

    BlockBuilder twoAtomsAlt;
    twoAtomsAlt.addEntity("1", "polymer");
    twoAtomsAlt.addAtom("ATOM", "C", "CA", "A", "ALA", "A", "1", "1", "1", "0.0", "0.0", "0.0");
    twoAtomsAlt.addAtom("ATOM", "C", "CA", "B", "ALA", "A", "1", "1", "1", "0.5", "0.0", "0.0");
    verifyPrepareParity(twoAtomsAlt.b, {}, "two_atoms_alt");
  }

  // 2. Exact boundary distances (1.5 A and 5.0 A +/- 1 ULP, coincident, 3-4-0, diagonal 5/sqrt(3))
  {
    cif::Block sc;
    sc["struct_conn"]["ptnr1_label_asym_id"] = {"A"};
    sc["struct_conn"]["ptnr1_label_seq_id"] = {"1"};
    sc["struct_conn"]["ptnr1_label_atom_id"] = {"CA"};
    sc["struct_conn"]["ptnr2_label_asym_id"] = {"A"};
    sc["struct_conn"]["ptnr2_label_seq_id"] = {"2"};
    sc["struct_conn"]["ptnr2_label_atom_id"] = {"CA"};

    const double d5 = 5.0;
    const double d5Minus = std::nextafter(5.0, 4.0);
    const double d5Plus = std::nextafter(5.0, 6.0);
    const double d15 = 1.5;
    const double d15Minus = std::nextafter(1.5, 1.0);
    const double d15Plus = std::nextafter(1.5, 2.0);
    const double diag5 = 5.0 / std::sqrt(3.0);

    const vector<std::array<double, 3>> offsets = {
        {0.0, 0.0, 0.0},
        {d15Minus, 0.0, 0.0},
        {d15, 0.0, 0.0},
        {d15Plus, 0.0, 0.0},
        {d5Minus, 0.0, 0.0},
        {d5, 0.0, 0.0},
        {d5Plus, 0.0, 0.0},
        {3.0, 4.0, 0.0},
        {std::nextafter(3.0, 2.0), 4.0, 0.0},
        {std::nextafter(3.0, 4.0), 4.0, 0.0},
        {diag5, diag5, diag5},
        {std::nextafter(diag5, 0.0), diag5, diag5},
        {std::nextafter(diag5, 10.0), diag5, diag5},
        {-d5, 0.0, 0.0},
        {-d5Plus, 0.0, 0.0},
    };
    for (size_t idx = 0; idx < offsets.size(); ++idx) {
      vector<fresh::Row> rows;
      rows.push_back(makeRow("A", 1, "ALA", "C", "C", "A", 0.0, 0.0, 0.0));
      rows.push_back(makeRow("A", 1, "ALA", "C", "C", "B", 100.0, 0.0, 0.0));
      rows.push_back(makeRow("A", 2, "ALA", "N", "N", "A", offsets[idx][0], offsets[idx][1], offsets[idx][2]));
      rows.push_back(makeRow("A", 2, "ALA", "N", "N", "C", 200.0, 0.0, 0.0));
      rows.push_back(makeRow("A", 3, "ALA", "CA", "C", "B", 0.0, 0.0, 0.0));
      rows.push_back(makeRow("A", 3, "ALA", "CA", "C", "C", offsets[idx][0], offsets[idx][1], offsets[idx][2]));
      verifyAltlocParity(rows, sc, {}, "boundary_dist_" + std::to_string(idx));
    }
  }

  // 3. Non-finite (NaN / +Inf / -Inf), negative cell boundaries, huge coordinates & overflow refusal
  {
    const double kNaN = std::numeric_limits<double>::quiet_NaN();
    const double kInf = std::numeric_limits<double>::infinity();
    cif::Block empty;

    // Non-finite coords in altlocs must be ignored from valid grid (no throw)
    vector<fresh::Row> nonFinite = {
        makeRow("A", 1, "ALA", "CA", "C", "A", kNaN, 0.0, 0.0),
        makeRow("A", 1, "ALA", "CA", "C", "B", kInf, -kInf, 0.0),
        makeRow("A", 2, "ALA", "CA", "C", "A", -5.0, -5.0001, -0.0),
        makeRow("A", 2, "ALA", "CA", "C", "B", -5.0, -5.0, 0.0),
        makeRow("A", 3, "ALA", "CA", "C", ".", kNaN, kInf, -kInf),
    };
    verifyAltlocParity(nonFinite, empty, {}, "altloc_nonfinite_and_negative");

    // Large safe coordinates near 1e15
    vector<fresh::Row> largeSafe = {
        makeRow("A", 1, "ALA", "CA", "C", "A", 1e15, -1e15, 5e14),
        makeRow("A", 1, "ALA", "CA", "C", "B", 1e15 + 1.0, -1e15, 5e14),
        makeRow("A", 2, "ALA", "CA", "C", "A", 1e15 + 2.0, -1e15, 5e14),
        makeRow("A", 2, "ALA", "CA", "C", "C", 1e15 + 20.0, -1e15, 5e14),
    };
    verifyAltlocParity(largeSafe, empty, {}, "altloc_large_safe_1e15");

    // Huge coordinates that exceed INT64_MAX/2 * 5 -> exact refuse() throw parity (even for 1 residue!)
    for (double bad : {1e20, -1e20, 1e30, -1e30, 1e300, -1e300, (double)(INT64_MAX / 2) * 5.0 + 1e15}) {
      vector<fresh::Row> huge1 = {makeRow("A", 1, "ALA", "CA", "C", "A", bad, 0.0, 0.0)};
      verifyAltlocParity(huge1, empty, {}, "altloc_huge_single_" + std::to_string(bad));
      vector<fresh::Row> huge2 = {
          makeRow("A", 1, "ALA", "CA", "C", "A", 0.0, 0.0, 0.0),
          makeRow("A", 2, "ALA", "CA", "C", "B", 0.0, bad, 0.0),
      };
      verifyAltlocParity(huge2, empty, {}, "altloc_huge_pair_" + std::to_string(bad));
    }
  }

  // 4. Multi-residue union where a residue lacks the winning letter (unassigned altloc dropped)
  //    AND >16 altloc letters on a single residue (triggers hash index fallback).
  {
    cif::Block empty;
    vector<fresh::Row> partial = {
        makeRow("A", 1, "ALA", "N", "N", ".", 0.0, 0.0, 0.0),
        makeRow("A", 1, "ALA", "CA", "C", "A", 1.0, 0.0, 0.0),
        makeRow("A", 1, "ALA", "CA", "C", "B", 1.1, 0.0, 0.0),
        makeRow("A", 2, "ALA", "CA", "C", "A", 2.0, 0.0, 0.0),
        makeRow("A", 3, "ALA", "CA", "C", "Z", 3.0, 0.0, 0.0),
    };
    verifyAltlocParity(partial, empty, {}, "altloc_unassigned_member");

    vector<fresh::Row> manyLetters;
    for (int l = 0; l < 24; ++l) {
      string alt = "L" + std::to_string(l);
      manyLetters.push_back(makeRow("A", 1, "ALA", "CA", "C", alt, 0.0, 0.0, 0.0));
      if (l % 2 == 0) manyLetters.push_back(makeRow("A", 2, "ALA", "CA", "C", alt, 2.0, 0.0, 0.0));
    }
    verifyAltlocParity(manyLetters, empty, {}, "altloc_many_letters_24");
  }

  // 5. Crystallization aids DSU edge cases: self-loops, duplicate bonds, dangling bonds, non-covale,
  //    negative/non-contiguous polymer seq IDs (-5, -1, 0, 100), duplicate (chain, effSeq) non-polymer
  //    keys where one is ZN and one is GOL (both auth="?"), and long covalent aid chains.
  {
    BlockBuilder bb;
    bb.addEntity("1", "polymer");
    bb.addEntity("2", "non-polymer");
    bb.addEntityPoly("1", "polypeptide(L)");
    bb.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", "-5", "10", "0", "0", "0");
    bb.addAtom("ATOM", "C", "CA", ".", "GLY", "A", "1", "-1", "11", "3.8", "0", "0");
    bb.addAtom("ATOM", "C", "CA", ".", "VAL", "A", "1", "0", "12", "7.6", "0", "0");
    bb.addAtom("ATOM", "C", "CA", ".", "SER", "A", "1", "100", "13", "11.4", "0", "0");
    // Bonded aid chain attached to polymer seq=-1
    bb.addAtom("HETATM", "C", "C1", ".", "GOL", "B", "2", ".", "201", "20", "0", "0");
    bb.addAtom("HETATM", "C", "C1", ".", "SO4", "B", "2", ".", "202", "23", "0", "0");
    // Unbonded aid with self-loop + non-covale link to polymer
    bb.addAtom("HETATM", "C", "C1", ".", "EDO", "C", "2", ".", "301", "40", "0", "0");
    // Duplicate (chain, effSeq) key: chain D auth="?" -> effSeq=0 for BOTH ZN (non-aid) and PEG (aid)
    bb.addAtom("HETATM", "ZN", "ZN", ".", "ZN", "D", "2", ".", "?", "60", "0", "0");
    bb.addAtom("HETATM", "C", "C1", ".", "PEG", "D", "2", ".", "?", "62", "0", "0");
    // Bonds: self-loop, duplicate, mixed-case COVALE, dangling, hydrog
    bb.addConn("covale", "B", ".", "201", "C1", "B", ".", "201", "C1");  // self-loop
    bb.addConn("COVALE", "A", "-1", "11", "CA", "B", ".", "201", "C1");
    bb.addConn("Covale", "A", "-1", "11", "CA", "B", ".", "201", "C1");  // duplicate
    bb.addConn("covale", "B", ".", "201", "C1", "B", ".", "202", "C1");
    bb.addConn("hydrog", "A", "0", "12", "CA", "C", ".", "301", "C1");   // non-covale
    bb.addConn("covale", "C", ".", "301", "C1", "C", ".", "301", "C1");  // self-loop on free aid
    bb.addConn("covale", "NOPE", "1", "1", "CA", "C", ".", "301", "C1"); // dangling
    verifyPrepareParity(bb.b, {}, "anyAid_edge_cases");
  }

  // 6. Lookup::add with multiple custom CCDs, duplicates, interleaved comp_id rows, standard override ignored
  {
    vector<cif::Block> ccds;
    ccds.push_back(makeCustomCcd("LG1", 8));
    ccds.push_back(makeCustomCcd("LG1", 4));  // duplicate comp_id in later block -> must be ignored
    ccds.push_back(makeCustomCcd("ALA", 2));  // standard CCD -> must be ignored
    // Interleaved comp_id rows within a single block
    cif::Block interleaved;
    interleaved["chem_comp"]["id"] = {"LG2", "LG3"};
    interleaved["chem_comp"]["type"] = {"NON-POLYMER", "NON-POLYMER"};
    interleaved["chem_comp_atom"]["comp_id"] = {"LG2", "LG3", "LG2", "LG3"};
    interleaved["chem_comp_atom"]["atom_id"] = {"C1", "N1", "C2", "N2"};
    interleaved["chem_comp_atom"]["alt_atom_id"] = {"A1", "B1", "A2", "B2"};
    interleaved["chem_comp_atom"]["type_symbol"] = {"c", "n", "o", "s"};
    interleaved["chem_comp_atom"]["charge"] = {"0", "1", "-1", "?"};
    interleaved["chem_comp_atom"]["pdbx_leaving_atom_flag"] = {"N", "Y", "N", "N"};
    ccds.push_back(interleaved);

    BlockBuilder bb;
    bb.addEntity("1", "non-polymer");
    bb.addAtom("HETATM", "C", "X1", ".", "LG1", "A", "1", ".", "1", "0", "0", "0");
    bb.addAtom("HETATM", "C", "EXTRA", ".", "LG1", "A", "1", ".", "1", "1", "0", "0");
    bb.addAtom("HETATM", "C", "A2", ".", "LG2", "B", "1", ".", "2", "5", "0", "0");
    bb.addAtom("HETATM", "N", "N1", ".", "LG3", "C", "1", ".", "3", "10", "0", "0");
    verifyPrepareParity(bb.b, ccds, "lookup_custom_interleaved_ccds");
  }

  // 7. Validation & refusal error paths
  {
    BlockBuilder mixed;
    mixed.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", "1", "1", "0", "0", "0");
    mixed.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", ".", "2", "1", "0", "0");
    verifyPrepareParity(mixed.b, {}, "refuse_mixed_seq");

    BlockBuilder multiEnt;
    multiEnt.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", "1", "1", "0", "0", "0");
    multiEnt.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "2", "2", "2", "1", "0", "0");
    verifyPrepareParity(multiEnt.b, {}, "refuse_multi_entity");

    BlockBuilder polyMissing;
    polyMissing.addEntity("1", "polymer");
    polyMissing.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", ".", "1", "0", "0", "0");
    verifyPrepareParity(polyMissing.b, {}, "refuse_poly_missing_seq");

    BlockBuilder elemX;
    elemX.addEntity("1", "polymer");
    elemX.addAtom("ATOM", "X", "CA", ".", "ALA", "A", "1", "1", "1", "0", "0", "0");
    elemX.addAtom("ATOM", "C", "CA", ".", "GLY", "A", "1", "2", "2", "3", "0", "0");
    verifyPrepareParity(elemX.b, {}, "refuse_poly_elem_X");
  }

  // 8. Randomized fuzzing (60 diverse complexes + 40 randomized altloc workloads)
  for (int trial = 0; trial < 60; ++trial) {
    Rng64 rng(0xC0FFEEULL + (uint64_t)trial * 7919ULL);
    const int nPoly = rng.randint(2, 60);
    const int nAlt = rng.randint(0, nPoly);
    const int nChainAid = rng.randint(0, 25);
    const int nFreeAid = rng.randint(0, 25);
    cif::Block blk = makeComplexBlock(nPoly, nAlt, nChainAid, nFreeAid, rng.next());
    verifyPrepareParity(blk, {}, "fuzz_complex_" + std::to_string(trial));
  }
  for (int trial = 0; trial < 40; ++trial) {
    Rng64 rng(0xBEEFULL + (uint64_t)trial * 104729ULL);
    const int nRes = rng.randint(1, 80);
    const int nAtoms = rng.randint(1, 6);
    const int nConfs = rng.randint(2, 5);
    const double sp = rng.uniform(2.5, 7.5);
    vector<fresh::Row> rows = makeAltlocWorkload(nRes, nAtoms, nConfs, sp, rng.next());
    // Sprinkle non-alt rows and NaN coords
    if (trial % 3 == 0 && !rows.empty()) {
      rows[0].xyz[0] = std::numeric_limits<double>::quiet_NaN();
      rows.push_back(makeRow("Z", 1, "GLY", "CA", "C", ".", 0.0, 0.0, 0.0));
    }
    cif::Block empty;
    verifyAltlocParity(rows, empty, {}, "fuzz_altloc_" + std::to_string(trial));
  }

  // 9. Large complex parity (2k..15k atoms, deep aid chain, dense altlocs)
  {
    cif::Block largeAid = makeComplexBlock(200, 50, 800, 400, 12345);
    verifyPrepareParity(largeAid, {}, "large_aid_chain_parity");

    vector<fresh::Row> largeAlt = makeAltlocWorkload(600, 4, 3, 4.2, 54321);
    cif::Block empty;
    verifyAltlocParity(largeAlt, empty, {}, "large_altloc_600res_parity");

    cif::Block largeFull = makeComplexBlock(800, 200, 150, 150, 99999);
    verifyPrepareParity(largeFull, {}, "large_full_complex_parity");
  }

  // 10. Offline ccdBlocksForRawBlock parity (standard CCDs, waters, invalid >5-char / non-alnum IDs,
  //     consecutive duplicate IDs, missing coords refusal — zero disk/network).
  {
    auto verifyCcdBlocksParity = [](const cif::Block& blk, const string& tag) {
      bool refThrew = false, optThrew = false;
      string refMsg, optMsg;
      vector<cif::Block> refOut, optOut;
      try {
        refOut = ref::ccdBlocksForRawBlock(blk, "");
      } catch (const std::exception& e) {
        refThrew = true;
        refMsg = e.what();
      }
      try {
        optOut = fresh::ccdBlocksForRawBlock(blk, "");
      } catch (const std::exception& e) {
        optThrew = true;
        optMsg = e.what();
      }
      require(refThrew == optThrew,
              tag + ": ccdBlocks throw mismatch refThrew=" + std::to_string(refThrew) +
                  " ('" + refMsg + "') optThrew=" + std::to_string(optThrew) + " ('" + optMsg + "')");
      if (refThrew) {
        require(refMsg == optMsg, tag + ": ccdBlocks msg mismatch ref='" + refMsg + "' opt='" + optMsg + "'");
      } else {
        require(refOut.size() == optOut.size(),
                tag + ": ccdBlocks count mismatch ref=" + std::to_string(refOut.size()) +
                    " opt=" + std::to_string(optOut.size()));
        for (size_t i = 0; i < refOut.size(); ++i) {
          assertBlocksEqual(refOut[i], optOut[i], tag + "_blk_" + std::to_string(i));
        }
      }
    };

    // Standard CCDs + waters + invalid IDs (>5 chars, non-alnum, empty) -> both return empty without I/O
    BlockBuilder stdOnly;
    stdOnly.addAtom("ATOM", "C", "CA", ".", "ALA", "A", "1", "1", "1", "0", "0", "0");
    stdOnly.addAtom("ATOM", "N", "N", ".", "ALA", "A", "1", "1", "1", "1", "0", "0");
    stdOnly.addAtom("ATOM", "C", "CA", ".", "GLY", "A", "1", "2", "2", "3", "0", "0");
    stdOnly.addAtom("HETATM", "O", "O", ".", "HOH", "W", "2", ".", "1", "5", "0", "0");
    stdOnly.addAtom("HETATM", "O", "O", ".", "HOH", "W", "2", ".", "2", "6", "0", "0");
    stdOnly.addAtom("HETATM", "O", "O", ".", "DOD", "W", "2", ".", "3", "7", "0", "0");
    stdOnly.addAtom("HETATM", "C", "C1", ".", "TOOLONG", "X", "3", ".", "1", "8", "0", "0");
    stdOnly.addAtom("HETATM", "C", "C1", ".", "BAD-1", "X", "3", ".", "2", "9", "0", "0");
    stdOnly.addAtom("HETATM", "C", "C1", ".", "A_B", "X", "3", ".", "3", "10", "0", "0");
    stdOnly.addAtom("HETATM", "C", "C1", ".", "", "X", "3", ".", "4", "11", "0", "0");
    verifyCcdBlocksParity(stdOnly.b, "ccdBlocks_std_water_invalid_offline");

    // Empty block (bare component list with no atom_site) -> both return empty
    cif::Block bare;
    verifyCcdBlocksParity(bare, "ccdBlocks_empty_block");

    // Missing coordinates with label_atom_id -> exact requireCoordinates refusal parity
    cif::Block missingCoords;
    missingCoords["atom_site"]["label_atom_id"] = {"CA"};
    missingCoords["atom_site"]["label_comp_id"] = {"ALA"};
    verifyCcdBlocksParity(missingCoords, "ccdBlocks_missing_coords_refuse");
  }
}

struct AbbaStats {
  string name;
  double baseMedMs = 0.0;
  double optMedMs = 0.0;
  double speedup = 0.0;
  int optWins = 0;
  int cycles = 0;
};

double median(vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

template <class BaseFn, class OptFn>
AbbaStats runAbba(const string& name, BaseFn&& baseFn, OptFn&& optFn, int cycles = 10, int innerReps = 1) {
  // Warmup & verify output sink (avoid C++20 deprecated volatile compound assignment)
  uint64_t accSink = 0;
  accSink += baseFn();
  accSink += optFn();

  vector<double> baseTimes, optTimes;
  baseTimes.reserve((size_t)cycles);
  optTimes.reserve((size_t)cycles);
  int wins = 0;

  auto timeMs = [&](auto&& fn) {
    const auto t0 = std::chrono::steady_clock::now();
    uint64_t acc = 0;
    for (int r = 0; r < innerReps; ++r) acc += fn();
    const auto t1 = std::chrono::steady_clock::now();
    accSink += acc;
    return std::chrono::duration<double, std::milli>(t1 - t0).count() / (double)innerReps;
  };

  for (int c = 0; c < cycles; ++c) {
    const double b1 = timeMs(baseFn);
    const double o1 = timeMs(optFn);
    const double o2 = timeMs(optFn);
    const double b2 = timeMs(baseFn);
    const double bm = 0.5 * (b1 + b2);
    const double om = 0.5 * (o1 + o2);
    baseTimes.push_back(bm);
    optTimes.push_back(om);
    if (om < bm) ++wins;
  }
  volatile uint64_t sink = accSink;
  (void)sink;

  AbbaStats s;
  s.name = name;
  s.baseMedMs = median(baseTimes);
  s.optMedMs = median(optTimes);
  s.speedup = s.optMedMs > 0.0 ? s.baseMedMs / s.optMedMs : 0.0;
  s.optWins = wins;
  s.cycles = cycles;
  return s;
}

void runBenchmarks() {
  std::printf("\n=== 10-Cycle Paired ABBA Benchmark (BASE=4014fd17, OPT=fresh.h) ===\n");
  std::printf("%-44s %10s %10s %9s %8s\n", "Workload", "Base(ms)", "Opt(ms)", "Speedup", "ABBA");
  std::printf("-------------------------------------------------------------------------------------\n");

  vector<AbbaStats> all;

  // 1. Tiny input (50 atoms, 0 altlocs, 0 aids) — zero regression check
  {
    cif::Block blk = makeComplexBlock(10, 0, 0, 0, 1001);
    verifyPrepareParity(blk, {}, "bench_tiny_parity");
    all.push_back(runAbba(
        "tiny_prepare_50atoms_noalt_noaid",
        [&]() -> uint64_t { return ref::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        [&]() -> uint64_t { return fresh::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        10, 200));
  }

  // 2. Medium altlocs: 200 residues x 5 atoms x 2-3 confs (~2,500 alt atoms)
  {
    vector<fresh::Row> rows = makeAltlocWorkload(200, 5, 3, 4.2, 2001);
    vector<ref::Row> rRows = toRefRows(rows);
    cif::Block empty;
    ref::Lookup rL;
    fresh::Lookup oL;
    verifyAltlocParity(rows, empty, {}, "bench_alt_med_parity");
    all.push_back(runAbba(
        "selectAltlocs_med_200res_2500atoms",
        [&]() -> uint64_t { return ref::selectAltlocsClashAware(rRows, empty, rL).size(); },
        [&]() -> uint64_t { return fresh::selectAltlocsClashAware(rows, empty, oL).size(); },
        10, 3));
  }

  // 3. Large altlocs: 1,000 residues x 5 atoms x 2-3 confs (~12,500 alt atoms)
  {
    vector<fresh::Row> rows = makeAltlocWorkload(1000, 5, 3, 4.2, 3001);
    vector<ref::Row> rRows = toRefRows(rows);
    cif::Block empty;
    ref::Lookup rL;
    fresh::Lookup oL;
    verifyAltlocParity(rows, empty, {}, "bench_alt_large_parity");
    all.push_back(runAbba(
        "selectAltlocs_large_1000res_12500atoms",
        [&]() -> uint64_t { return ref::selectAltlocsClashAware(rRows, empty, rL).size(); },
        [&]() -> uint64_t { return fresh::selectAltlocsClashAware(rows, empty, oL).size(); },
        10, 1));
  }

  // 4. Deep covalent crystallization-aid chain (anyAid DSU O(M^2 log M) -> O(M alpha(M)))
  {
    cif::Block blk = makeComplexBlock(300, 0, 2000, 500, 4001);
    verifyPrepareParity(blk, {}, "bench_aid_chain_2500_parity");
    all.push_back(runAbba(
        "prepare_anyAid_chain_2000covale_500free",
        [&]() -> uint64_t { return ref::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        [&]() -> uint64_t { return fresh::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        10, 1));
  }

  // 5. Large full raw complex (1,200 poly res, 400 altloc res, 600 chained + 400 free aids, ~12k-22k atoms)
  {
    cif::Block blk = makeComplexBlock(1200, 400, 600, 400, 5001);
    verifyPrepareParity(blk, {}, "bench_full_large_parity");
    all.push_back(runAbba(
        "prepare_full_large_complex_1200res_400alt",
        [&]() -> uint64_t { return ref::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        [&]() -> uint64_t { return fresh::prepareFreshBlock(blk, {}).at("atom_site").at("id").size(); },
        10, 1));
  }

  // 6. Multi-block CCD Lookup::add (400 custom CCD blocks, O(B^2 log B) -> O(B))
  {
    vector<cif::Block> ccds;
    ccds.reserve(400);
    for (int i = 0; i < 400; ++i) ccds.push_back(makeCustomCcd("C" + std::to_string(1000 + i), 12));
    // Pre-timing bit-exact parity assertion for Lookup::add + addTypes + operator()
    {
      ref::Lookup rL;
      fresh::Lookup oL;
      for (const auto& c : ccds) {
        rL.add(c);
        rL.addTypes(c);
        oL.add(c);
        oL.addTypes(c);
      }
      require(rL.fromCat.size() == oL.fromCat.size(), "bench_lookup_400: fromCat size mismatch");
      for (int i = 0; i < 400; ++i) {
        const string cid = "C" + std::to_string(1000 + i);
        const auto rt = rL(cid);
        const auto ot = oL(cid);
        require(rt.has_value() && ot.has_value(), "bench_lookup_400: missing template " + cid);
        require(rt->type == ot->type && rt->atoms.size() == ot->atoms.size(),
                "bench_lookup_400: template header mismatch " + cid);
        for (size_t a = 0; a < rt->atoms.size(); ++a) {
          const auto& ra = rt->atoms[a];
          const auto& oa = ot->atoms[a];
          require(ra.name == oa.name && ra.alt == oa.alt && ra.element == oa.element &&
                      ra.charge == oa.charge && ra.leaving == oa.leaving,
                  "bench_lookup_400: atom mismatch " + cid);
        }
      }
    }
    all.push_back(runAbba(
        "lookup_add_400_custom_ccd_blocks",
        [&]() -> uint64_t {
          ref::Lookup l;
          for (const auto& c : ccds) l.add(c);
          return l.fromCat.size();
        },
        [&]() -> uint64_t {
          fresh::Lookup l;
          for (const auto& c : ccds) l.add(c);
          return l.fromCat.size();
        },
        10, 2));
  }

  for (const auto& s : all) {
    std::printf("%-44s %10.3f %10.3f %8.2fx %5d/%d\n",
                s.name.c_str(), s.baseMedMs, s.optMedMs, s.speedup, s.optWins, s.cycles);
  }
}

}  // namespace

int main(int argc, char** argv) {
  bool bench = false;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) bench = true;
  }
  testEdgeCasesParity();
  std::printf("fresh_perf_parity_test: PASS (%d parity checks, 0 diffs)\n", gChecks);
  if (bench) runBenchmarks();
  return 0;
}
