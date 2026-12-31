// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "model/SequentialDesignModel.h"

namespace KEPLER_FORMAL::SEC {

// The first of the two stages of the comparison: one input sequence that takes
// every register behind an output, in both designs, from the unknown value to
// a known one (Kaiss, Goldenberg, Hanna and Khasidashvili, "Seqver: A
// Sequential Equivalence Verifier for Hardware Designs", ICCD 2006, section
// III). The second stage compares the designs from the state it ends in. An
// output without such a sequence does not get to the second stage.
//
// A register with a declared start value starts at it: registers have initial
// values that define what they do at time 0, and the designs are compared with
// respect to these (Baumgartner, Mony, Paruthi, Kanzelman and Janssen, "Scalable
// Sequential Equivalence Checking across Arbitrary Design Transformations", ICCD
// 2006, section II). Every other register starts unknown, and none is taken to
// power up alike in the two designs. An output whose registers all have a known
// value at the start has a sequence of no steps. Inputs are always 0 or 1, and
// unknown values follow the rules for "and", "or", "not" and the step in time
// (Khasidashvili and Hanna, "SAT-based methods for sequential hardware
// equivalence verification without synchronization", ENTCS 89(4), 2003, section
// 4). Every output is a circuit of its own (the same article, section 2; Kaiss
// and others, section II).
//
// How the sequence is searched for is ours, and decides only whether one is
// found: the declared reset first, then random inputs.
struct StartStateSearch {
  std::array<const SequentialDesignModel*, 2> models{};
  // The shared inputs and the compared outputs, by their key in each design.
  std::vector<std::array<SignalKey, 2>> inputs;
  std::vector<std::array<SignalKey, 2>> outputs;
  // The declared reset: positions in `inputs` with the active values, and how
  // many clock cycles they are held.
  std::vector<std::pair<size_t, bool>> resetInputs;
  size_t resetCycles = 0;
  // Counted work, so that a run always gives the same answer: the steps tried
  // after the reset, and the gates evaluated.
  size_t steps = 2048;
  uint64_t work = uint64_t{1} << 32;
};

// One sequence, for the outputs it starts up.
struct StartState {
  // Positions in StartStateSearch::outputs.
  std::vector<size_t> outputs;
  // The value of every state bit behind them where the sequence ends.
  std::array<std::unordered_map<SignalKey, bool, SignalKeyHash>, 2> state;
  // The value of every input in every step.
  std::vector<std::vector<bool>> inputs;
};

struct StartStates {
  std::vector<StartState> found;
  // The outputs without a sequence.
  std::vector<size_t> notFound;
  // The outputs that read a register, in either design, without a known value
  // from its declared start value and the declared reset alone.
  std::vector<bool> unknownAfterReset;
  // The state bits of each design in that condition.
  std::array<std::vector<SignalKey>, 2> unknownStateAfterReset;
};

StartStates findStartStates(const StartStateSearch& search, bool diagnostics = false);

}  // namespace KEPLER_FORMAL::SEC
