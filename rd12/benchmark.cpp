#include "Tautomer.h"
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SanitException.h>
#include <RDGeneral/RDLog.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace RDKit;
using namespace RDKit::MolStandardize;

int main(int argc, char **argv) {
  RDLog::InitLogs();
  if (argc != 2) return 2;
  std::ifstream input(argv[1]);
  if (!input) return 2;
  std::vector<std::unique_ptr<ROMol>> molecules;
  std::string smi, id;
  size_t rejected = 0;
  while (input >> smi >> id) {
    try {
      std::unique_ptr<ROMol> mol(SmilesToMol(smi));
      if (mol) molecules.push_back(std::move(mol));
      else ++rejected;
    } catch (const AtomValenceException &) {
      ++rejected;
    }
  }
  if (molecules.size() != 4991 || rejected != 8) return 3;
  TautomerEnumerator te;
  size_t atoms = 0;
  const auto start = std::chrono::steady_clock::now();
  for (const auto &mol : molecules) {
    std::unique_ptr<ROMol> result(te.canonicalize(*mol));
    if (!result) return 4;
    atoms += result->getNumAtoms();
  }
  const auto elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - start).count();
  std::cout << "molecules=" << molecules.size() << " rejected=" << rejected
            << " atoms=" << atoms << " canonical_seconds=" << elapsed
            << std::endl;
}
