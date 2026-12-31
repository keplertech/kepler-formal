// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <cstddef>
#include <unordered_map>
#include <utility>
#include <vector>

#include "model/SequentialDesignModel.h"

namespace KEPLER_FORMAL::SEC {

// Where the comparison of two designs starts: a state that the designs or a
// declared reset give, never one that SEC picks. Both rules are from
// Baumgartner, Mony, Paruthi, Kanzelman and Janssen, "Scalable Sequential
// Equivalence Checking across Arbitrary Design Transformations", ICCD 2006,
// section II:
//
// - Registers have initial values that define what they do at time 0. Without a
//   declared reset a register starts at its declared start value, and unknown
//   without one.
// - With a declared reset every register starts unknown. The reset is simulated
//   on three values with every other input unknown, and the state it ends in is
//   the start. The clocks run while the reset is held. What counts is the value
//   a register shows: a latch that is open shows its data, whatever it held.
//
// How the clocks run in the reset does not limit the result. The comparison
// leaves every input free, clocks and resets included, so a proof gives a pair
// of states that no input can tell apart. After any input sequence that brings
// both designs from every power-up state to one known behavior the designs then
// agree (Khasidashvili, Kaiss and Bustan, FMCAD 2009, named below, theorem 3.1;
// Moon, Bjesse and Pixley, "A Compositional Approach to the Combination of
// Combinational and Sequential Equivalence Checking of Circuits Without Known
// Reset States", DATE 2007, section 4). The simulated reset shows that such a
// sequence exists.
//
// No register is taken to power up alike in the two designs. An output is
// compared if no register without a known value is behind it at the start, in
// either design; nothing is claimed about the others. No input sequence can then
// make the output unknown, which is what the start has to guarantee
// (Khasidashvili, Kaiss and Bustan, "A Compositional Theory for Post-Reboot
// Observational Equivalence Checking of Hardware", FMCAD 2009, definition 4.2,
// lemma 4.3 and section V.C). Unknown values follow the rules for "and", "or",
// "not" and the step in time of Khasidashvili and Hanna, "SAT-based methods for
// sequential hardware equivalence verification without synchronization", ENTCS
// 89(4), 2003, section 4. Every output is a circuit of its own (the same
// article, section 2).
struct StartStateRequest {
  std::array<const SequentialDesignModel*, 2> models{};
  // The shared inputs and the outputs, by their key in each design.
  std::vector<std::array<SignalKey, 2>> inputs;
  std::vector<std::array<SignalKey, 2>> outputs;
  // The declared reset: positions in `inputs` with the active values, and how
  // many clock cycles they are held.
  std::vector<std::pair<size_t, bool>> resetInputs;
  size_t resetCycles = 0;
};

struct StartState {
  // Positions in StartStateRequest::outputs.
  std::vector<size_t> compared;
  std::vector<size_t> notCompared;
  // The value of every state bit behind the compared outputs.
  std::array<std::unordered_map<SignalKey, bool, SignalKeyHash>, 2> state;
  // The registers of each design without a known value.
  std::array<std::vector<SignalKey>, 2> unknownState;
  // The inputs that clock pins read and whose value before the first compared
  // step is open. Their state bit has the value 0 in `state`; see
  // startAtAnyLevel() (ClockLevels.h).
  std::array<std::vector<SignalKey>, 2> openLevels;
  // The value of every input in every step of the reset, 0 if unknown.
  std::vector<std::vector<bool>> resetTrace;
};

StartState findStartState(const StartStateRequest& request);

}  // namespace KEPLER_FORMAL::SEC
