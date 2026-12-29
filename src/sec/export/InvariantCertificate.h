// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "../../config/Config.h"
#include "export/SafetyModel.h"

namespace KEPLER_FORMAL::SEC {

// A clause over states of a SafetyModel, by index: one of them has the value
// next to it.
using StateFact = std::vector<std::pair<size_t, bool>>;

// Why some outputs of a SafetyModel are right in every step: an invariant that
// holds in the first checked step, that one step keeps, and that excludes a
// wrong output.
struct InvariantCertificate {
  std::vector<StateFact> invariant;
  // Facts after 0, 1, 2, ... steps of the reset window. When there are fewer
  // entries than steps, the last one is kept by every further reset step.
  // Without a window, the one entry is what the start states give.
  std::vector<std::vector<StateFact>> window;
  // Outputs it covers, by index.
  std::vector<size_t> outputs;
  // The covered outputs being right in a step is part of what one step keeps.
  bool assumesOutputs = false;
  // Why the search ended early, empty otherwise.
  std::string stopped;
};

// Looks for a certificate among `facts`, clauses over state symbols that an
// engine or a pass reports as proved. Nothing about them is trusted: a fact
// that the model does not confirm is dropped, and an output that the rest does
// not cover is left out. Dropping what one step does not keep until nothing
// more falls is the fixed point of C. A. J. van Eijk, "Sequential equivalence
// checking based on structural similarities" (IEEE TCAD 19(7), 2000), here on
// clauses instead of signal pairs. What is left is an inductive invariant, the
// certificate of E. Yu, A. Biere and K. Heljanko, "Progress in Certifying
// Hardware Model Checking Results" (CAV 2021).
InvariantCertificate certifyInvariant(
    const SafetyModel& model,
    const std::vector<std::vector<std::pair<size_t, bool>>>& facts,
    Config::SolverType solverType);

// A run of the model from a start state to a wrong output.
struct ModelTrace {
  // One value per state of the model, then one list of input values per step.
  std::vector<bool> start;
  std::vector<std::vector<bool>> inputs;
  // The last step shows the wrong output, by index.
  size_t output = 0;
};

// Completes the input values `known`, one list of input symbols with values per
// step from the start on, to a run that shows a wrong output in one of these
// steps. Returns false when there is none within the solver budget.
bool findModelTrace(const SafetyModel& model,
                    const std::vector<std::vector<std::pair<size_t, bool>>>& known,
                    Config::SolverType solverType, ModelTrace& trace);

// The values of all nodes for one state and one input value list.
std::vector<bool> evaluateNodes(const SafetyModel& model,
                                const std::vector<bool>& state,
                                const std::vector<bool>& inputs);

}  // namespace KEPLER_FORMAL::SEC
