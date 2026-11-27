#include "Tautomer.h"
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SanitException.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/RDLog.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace RDKit;
using namespace RDKit::MolStandardize;
namespace TS = TautomerScoringFunctions;
using Clock = std::chrono::steady_clock;

struct Stats {
  size_t molecules = 0, forms = 0, scoreDiff = 0, canonicalDiff = 0;
  double optimizedMs = 0, fullMs = 0;
};

void check(const std::string &smi, const std::string &id, Stats &stats,
           bool targeted, std::string &stage) {
  stage = "parse";
  std::unique_ptr<ROMol> mol(SmilesToMol(smi));
  if (!mol) {
    if (targeted) throw std::runtime_error("invalid targeted input");
    return;
  }
  stage = "enumerate";
  TautomerEnumerator te;
  auto res = te.enumerate(*mol);
  if (res.empty()) return;
  ++stats.molecules;
  stage = "score";
  auto opt = TS::makeOptimizedScorer(*mol);
  bool diff = false;
  for (size_t i = 0; i < res.size(); ++i) {
    const auto &t = *res[i];
    ++stats.forms;
    auto a = opt(t);
    auto b = TS::scoreTautomer(t);
    if (a != b) {
      ++stats.scoreDiff;
      diff = true;
      if (targeted)
        std::cout << "SCORE " << id << " " << MolToSmiles(t)
                  << " optimized=" << a << " full=" << b << "\n";
    }
  }
  // Measure scoring separately, including the optimized scorer's prefilter.
  // Alternate order to reduce systematic warm-cache bias.
  for (int i = 0; i < 3; ++i) {
    auto measure = [&](bool optimized) {
      auto start = Clock::now();
      long sum = 0;
      if (optimized) {
        auto scorer = TS::makeOptimizedScorer(*mol);
        for (size_t j = 0; j < res.size(); ++j) sum += scorer(*res[j]);
      } else {
        for (size_t j = 0; j < res.size(); ++j) sum += TS::scoreTautomer(*res[j]);
      }
      auto elapsed = std::chrono::duration<double, std::milli>(
          Clock::now() - start).count();
      if (optimized) stats.optimizedMs += elapsed;
      else stats.fullMs += elapsed;
      return sum;
    };
    if (i % 2) { measure(false); measure(true); }
    else { measure(true); measure(false); }
  }
  stage = "canonicalize-default";
  std::unique_ptr<ROMol> actual(te.canonicalize(*mol));
  stage = "canonicalize-full";
  std::unique_ptr<ROMol> reference(te.canonicalize(*mol, TS::scoreTautomer));
  stage = "canonical-smiles";
  auto a = MolToSmiles(*actual), b = MolToSmiles(*reference);
  if (a != b) {
    ++stats.canonicalDiff;
    std::cout << "CANONICAL " << id << " input=" << smi
                << " optimized=" << a << " full=" << b << "\n";
  }
  if (targeted) std::cout << "CASE " << id << " scoreDiff=" << diff
                          << " canonicalDiff=" << (a != b) << "\n";
}

void report(const char *name, const Stats &s) {
  std::cout << "SUMMARY " << name << " molecules=" << s.molecules
            << " forms=" << s.forms << " scoreDiff=" << s.scoreDiff
            << " canonicalDiff=" << s.canonicalDiff
            << " optimizedScoreMs=" << s.optimizedMs
            << " fullScoreMs=" << s.fullMs << std::endl;
}

int main(int argc, char **argv) {
  RDLog::InitLogs();
  if (argc != 3) return 2;
  Stats target, corpus;
  const std::vector<std::string> cases = {
    "N=C1NC(=O)CS1",
    "N=C1NC(=O)[CH](S1)C2=CC=CC=C2",
    "N=C1C=CC(C(=O)O)C=N1",
    "Nc1nc(O)cs1",
    "N=c1[nH]c(O)cs1",
    // NCI 3822: aromaticity-sensitive benzoquinone connectivity filter.
    "OC1=NC2=C(C=C(C=C2C(=N1)O)[N+]([O-])=O)[N+]([O-])=O"
  };
  std::string stage;
  for (size_t i = 0; i < cases.size(); ++i)
    check(cases[i], std::to_string(i), target, true, stage);
  report("target", target);
  std::ifstream in(argv[1]);
  if (!in) throw std::runtime_error("cannot open NCI corpus");
  std::string line, smi, id;
  size_t rows = 0, rejected = 0, empty = 0;
  while (std::getline(in, line)) {
    std::istringstream row(line);
    if (!(row >> smi >> id)) continue;
    ++rows;
    Stats one;
    try {
      check(smi, id, one, false, stage);
    } catch (const AtomValenceException &e) {
      ++rejected;
      std::cout << "VALENCE " << id << " " << stage << " " << smi
                << " " << e.what() << std::endl;
      continue;
    }
    if (!one.molecules) {
      ++empty;
      std::cout << "EMPTY " << id << " " << stage << " " << smi << std::endl;
      continue;
    }
    corpus.molecules += one.molecules;
    corpus.forms += one.forms;
    corpus.scoreDiff += one.scoreDiff;
    corpus.canonicalDiff += one.canonicalDiff;
    corpus.optimizedMs += one.optimizedMs;
    corpus.fullMs += one.fullMs;
    if (one.scoreDiff || one.canonicalDiff)
      std::cout << "DIFF " << id << " score=" << one.scoreDiff
                << " canonical=" << one.canonicalDiff << "\n";
  }
  std::cout << "COVERAGE rows=" << rows << " valence=" << rejected
            << " empty=" << empty << std::endl;

  report("corpus", corpus);
  if (corpus.molecules < 4900 || rows != corpus.molecules + rejected + empty) return 3;
  const std::string mode(argv[2]);
  if (mode == "baseline") return target.canonicalDiff > 0 ? 0 : 4;
  if (mode == "fixed") return target.scoreDiff == 0 && target.canonicalDiff == 0 ? 0 : 5;
  return 2;
}
