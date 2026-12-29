// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "../../config/Config.h"
#include "export/SafetyModel.h"

namespace KEPLER_FORMAL::SEC {

struct KInductionProblem;

// Writes one proof obligation as a Lean project: `Model.lean` with the
// transition system and the claim, before anything is proved, and afterwards
// `Proof.lean` or `Counterexample.lean`. `lake build` in the folder lets Lean
// check them without kepler-formal.
class LeanExport {
 public:
  // Copies the prepared problem and writes the claim. Throws when it cannot
  // be written.
  LeanExport(std::filesystem::path directory, const KInductionProblem& problem,
             const std::map<size_t, std::string>& stateNames,
             Config::SolverType solverType);

  // Writes a proof of the outputs that `facts` cover on the copied problem.
  // Returns what was written, for the log.
  std::string writeProof(
      const std::vector<std::vector<std::pair<size_t, bool>>>& facts) const;

  // Writes a run that breaks the claim. `inputs` holds the known input values
  // by symbol, one list per step from the start on.
  std::string writeCounterexample(
      const std::vector<std::vector<std::pair<size_t, bool>>>& inputs) const;

 private:
  void write(const char* name, const std::string& text) const;

  std::filesystem::path directory_;
  SafetyModel model_;
  Config::SolverType solverType_;
};

}  // namespace KEPLER_FORMAL::SEC
