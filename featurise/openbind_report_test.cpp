// c++ -std=c++17 -O2 -ffp-contract=off -pthread featurise/openbind_report_test.cpp -ldl -o /tmp/openbind_report_test && /tmp/openbind_report_test
// Input faults found in OpenBind-0 folds: a paired-only ColabFold A3M, a ligand's chain id, crystal waters, lone-pair stereo, a bond to
// a metal.
#include "chem.h"
#include "af3_export.h"
#include "folding_input.h"
#include "input_stereo.h"
#include "../structure.h"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <unistd.h>
using namespace lf;
static int failed = 0;
static void check(bool ok, const char* what) { if (!ok) { ++failed; std::cerr << "FAIL: " << what << "\n"; } }

static std::string stereo(const std::string& atoms, const std::string& bonds) {
  const std::string ccd = "data_LIG\n_chem_comp.id LIG\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
    "_chem_comp_atom.charge\n_chem_comp_atom.pdbx_stereo_config\n_chem_comp_atom.pdbx_model_Cartn_x_ideal\n"
    "_chem_comp_atom.pdbx_model_Cartn_y_ideal\n_chem_comp_atom.pdbx_model_Cartn_z_ideal\n" + atoms +
    "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n"
    "_chem_comp_bond.pdbx_stereo_config\n" + bonds;
  try { input::validateCcdReferences(ccd); } catch (const std::exception& e) { return e.what(); }
  return "";
}

int main() {
  { // paired rows alone: the block whole, no unpaired side; with a tail, both; any other file untouched
    const std::string pairs = "#4,4\t1,1\n>101\t102\nAAAACCCC\n>a\ta\nDDDDEEEE\n>b\tb\nDDDDFFFF\n>c\tc\nGGGGHHHH";
    const std::vector<std::string> chains = {"AAAA", "CCCC"};
    for (const std::string& text : {pairs, pairs + "\n"}) {
      std::vector<std::string> u = {text}, p;
      check(splitColabFoldA3m(u, p, chains) && u.empty() && p.size() == 1 && p[0] == text, "a paired-only A3M is its paired block");
    }
    std::vector<std::string> u = {pairs + "\n>101\nAAAA----\n>u\nKKKK----\n>102\n----CCCC\n"}, p;
    check(splitColabFoldA3m(u, p, chains) && u.size() == 2 && p[0] == pairs + "\n", "an A3M with a tail splits as before");
    for (const std::string& text : {std::string(">q\nAAAACCCC\n>a\nDDDDEEEE\n"), std::string("#8\t1\n>101\nAAAACCCC\n"), std::string("#"), std::string()}) {
      u = {text}; p.clear();
      check(!splitColabFoldA3m(u, p, chains) && u[0] == text && p.empty(), "another file is left alone");
    }
  }
  { // a file saved on Windows reads as its twin
    const std::string path = "/tmp/openbind_report_" + std::to_string(getpid()) + ".a3m";
    auto read = [&](const std::string& text) { std::ofstream(path, std::ios::binary) << text; const auto s = readAlignment(path); std::remove(path.c_str()); return s; };
    check(read("#4,4\t1,1\r\n>101\t102\r\nAAAACCCC\r\n>101\r\nAAAA----\r\n") == "#4,4\t1,1\n>101\t102\nAAAACCCC\n>101\nAAAA----\n", "Windows line ends");
    check(read("\r\n") == "\n" && read("") == "" && read("a\rb\n") == "a\rb\n" && read(">q\nAC") == ">q\nAC" && read("A\r\nB") == "A\nB", "other line ends stay");
  }
  // a chain that the job does not name takes no named chain's id
  check(outputChainLabel(2, {"B"}) == "C" && outputChainLabel(1, {"B"}) == "B" && outputChainLabel(3, {"B"}) == "D", "a ligand beside B");
  check(outputChainLabel(3, {"A", "D"}) == "C" && outputChainLabel(4, {"A", "D"}) == "E", "a ligand passes a later id");
  check(outputChainLabel(2, {"A"}) == "B" && outputChainLabel(27, {}) == "AA", "the usual letters");
  { // waters go, and the contacts that name one; ligands and metals stay
    auto block = [](std::vector<std::string> codes) {
      input::Block b; b["atom_site"]["label_comp_id"] = codes; b["atom_site"]["id"] = {};
      for (size_t i = 0; i < codes.size(); ++i) b["atom_site"]["id"].push_back(std::to_string(i + 1));
      b["struct_conn"]["ptnr1_label_comp_id"] = {"CYS", "MG"}; b["struct_conn"]["ptnr2_label_comp_id"] = {"CYS", "HOH"};
      return b;
    };
    auto dry = input::withoutWaters(block({"ALA", "HOH", "MG", "DOD", "ATP"}));
    check(dry["atom_site"]["id"] == std::vector<std::string>({"1", "3", "5"}), "the atoms that are no water");
    check(dry["struct_conn"]["ptnr1_label_comp_id"] == std::vector<std::string>({"CYS"}), "the contacts of no water");
    check(input::withoutWaters(block({"ALA", "MG"}))["struct_conn"]["ptnr1_label_comp_id"].size() == 2, "a file without waters");
    auto indexed = block({"ALA", "HOH"}); indexed["condition"]["idx0"] = {"1"};
    check(input::withoutWaters(indexed)["atom_site"]["id"].size() == 2, "atom-index annotations keep every row");
  }
  { // a sulfonium's lone pair is its fourth substituent, an imine nitrogen's its second. O > the longer carbon > the methyl here
    auto s = [](const char* config, const char* z) {
      return stereo(std::string("LIG S1 S 1 ") + config + " 0 0 0\nLIG O1 O 0 N 1.0 0.0 " + z + "\nLIG C1 C 0 N -0.5 0.866 " + z +
                    "\nLIG F1 F 0 N -1.0 1.732 " + z + "\nLIG C2 C 0 N -0.5 -0.866 " + z + "\n",
                    "LIG S1 O1 SING N\nLIG S1 C1 SING N\nLIG C1 F1 SING N\nLIG S1 C2 SING N\n");
    };
    // (from opposite the lone pair, which z = 0.5 puts below, O1 > C1 > C2 turn counter-clockwise: S)
    check(s("S", "0.5").empty() && !s("R", "0.5").empty() && s("R", "-0.5").empty() && !s("S", "-0.5").empty(), "a sulfonium's hand");
    auto imine = [](const char* config) {
      return stereo("LIG C1 C 0 N 0 0 0\nLIG N1 N 0 N 1.3 0 0\nLIG O1 O 0 N -0.6 1.0 0\nLIG C2 C 0 N -0.6 -1.0 0\nLIG O2 O 0 N 1.9 1.0 0\n",
                    std::string("LIG C1 N1 DOUB ") + config + "\nLIG C1 O1 SING N\nLIG C1 C2 SING N\nLIG N1 O2 SING N\n");
    };
    check(imine("Z").empty() && !imine("E").empty(), "an imine's side");
    check(!stereo("LIG C1 C 0 R 0 0 0\nLIG O1 O 0 N 1 0 0.5\nLIG N1 N 0 N -0.5 0.866 0.5\nLIG C2 C 0 N -0.5 -0.866 0.5\n",
                  "LIG C1 O1 SING N\nLIG C1 N1 SING N\nLIG C1 C2 SING N\n").empty(), "a carbon still needs four neighbours");
  }
  { // OpenBind-0: a declared bond from a one-token residue to a metal is no token bond; one to a covalent ligand atomises its residue
    const std::string stem = "/tmp/openbind_report_" + std::to_string(getpid());
    std::ofstream(stem + ".cif") << "data_ZN\n_chem_comp.id ZN\n_chem_comp.type NON-POLYMER\nloop_\n_chem_comp_atom.atom_id\n"
        "_chem_comp_atom.type_symbol\n_chem_comp_atom.charge\nZN ZN 2\n#\n";
    auto bonded = [&](const std::string& pairs, std::vector<std::string> flags) {
      std::ofstream(stem + ".json") << R"({"name":"m","dialect":"alphafold3","version":2,"modelSeeds":[1],"sequences":[{"protein":{"id":"A","sequence":"ADC"}},)"
          R"({"ligand":{"id":"B","ccdCodes":["ZN"]}}])" << pairs << "}";
      for (const char* f : {"--no-weights", "--family=openbind0"}) flags.push_back(f);
      flags.push_back("--job=" + stem + ".json"); flags.push_back("--ccd=" + stem + ".cif");
      const auto out = exportAf3(Args(flags));
      std::pair<int, int> n{out.tokens, 0};
      for (const auto& e : out.entries.list) if (e.name.find("ond") != std::string::npos) ++n.second;
      return n;
    };
    check(bonded(R"(,"bondedAtomPairs":[[["A",2,"OD1"],["B",1,"ZN"]]])", {}) == bonded("", {}), "a metal's bond leaves the features alone");
    std::remove((stem + ".json").c_str()); std::remove((stem + ".cif").c_str());
  }
  std::cout << (failed ? "FAILED\n" : "ok\n");
  return failed != 0;
}
