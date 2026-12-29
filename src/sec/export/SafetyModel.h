// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace KEPLER_FORMAL::SEC {

struct KInductionProblem;

// The prepared proof obligation copied into a plain gate list: registers with
// their start and next values, inputs, and one signal per checked output that
// is 1 in a step where the output is wrong. The copy is taken before any pass
// changes the problem and shares nothing with it, so what is checked on it does
// not depend on those passes.
struct SafetyModel {
  enum class Kind : uint8_t { False, True, Input, State, Not, And, Or, Xor };
  using NodeId = uint32_t;
  struct Node {
    Kind kind = Kind::False;
    // Operands of a gate, always earlier nodes.
    NodeId left = 0;
    NodeId right = 0;
  };
  struct Signal {
    // The symbol of the prepared problem.
    size_t symbol = 0;
    NodeId node = 0;
    std::string name;
  };

  std::vector<Node> nodes;
  std::vector<Signal> inputs;
  std::vector<Signal> states;
  // Aligned with `states`.
  std::vector<NodeId> next;
  // Start value of a state, by index. A state without one starts free.
  std::map<size_t, bool> startValues;
  // Signals over the states that are 1 in every start state.
  std::vector<NodeId> startConditions;
  // Clauses over state symbols that the encoding gives by itself, such as "a
  // value is never neither 0 nor 1". Candidates for an invariant, not
  // assumptions.
  std::vector<std::vector<std::pair<size_t, bool>>> encodingFacts;

  // The two signals of a register in the dual-rail encoding, "can be 1" and "can
  // be 0", by index of the states.
  std::vector<std::pair<size_t, size_t>> rails;

  // Reset window: each input of `resetInputs`, by index, holds its value in
  // the first `resetCycles` steps and the opposite value afterwards.
  size_t resetCycles = 0;
  std::vector<std::pair<size_t, bool>> resetInputs;
  // The outputs are assumed right in the first step after the window, and
  // checked in the later ones.
  bool assumesFirstStep = false;

  std::vector<std::string> outputs;
  // Aligned with `outputs`.
  std::vector<NodeId> mismatch;
};

// `stateNames` gives display names of state symbols, for a reader only. Throws
// when the problem cannot be written as such a model.
SafetyModel buildSafetyModel(
    const KInductionProblem& problem,
    const std::map<size_t, std::string>& stateNames = {});

// How each node follows the states: bit 0 set when it can rise with one of them,
// bit 1 when it can fall. A node with neither reads no state.
std::vector<uint8_t> statePolarity(const SafetyModel& model);

}  // namespace KEPLER_FORMAL::SEC
