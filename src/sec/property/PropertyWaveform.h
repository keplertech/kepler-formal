// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "BoolExpr.h"
#include "kinduction/KInductionEngine.h"
#include "model/SequentialDesignModel.h"

namespace KEPLER_FORMAL::SEC {

// One signal of a waveform. The name is hierarchical: scopes separated by
// dots, then the signal, then an optional bit index ("u_core.count[2]"). The
// bits of one signal are shown together as a vector.
struct WaveformSignal {
  std::string name;
  // Value in a step: a formula over the variables of the replayed model.
  BoolExpr* value = nullptr;
  // A clock has no formula: it runs, one period per step.
  bool clock = false;
  // What a replay on the source design does with the signal: it drives an
  // input of the top design in every step, and it gives a register its
  // first value.
  enum class Role { Shown, Input, Register };
  Role role = Role::Shown;
  // Range the source declares for the vector of the bit: {7, 0} for
  // "[7:0]".
  std::optional<std::pair<int, int>> range;
};

struct WaveformRequest {
  // Scope that holds every signal: the name of the top design.
  std::string top;
  std::vector<WaveformSignal> signals;
  // The trace is expected to end in a step where this formula is 1.
  BoolExpr* bad = nullptr;
  // First lines of the header comment.
  std::vector<std::string> comment;
};

// Time, in the nanoseconds of the waveform, of the rising clock edge that
// samples a step. A step lasts one clock period.
size_t waveformSampleTime(size_t step);

// Replays a trace on the model it was found on, from the initial state and
// with the input values of the trace, and returns the values of the requested
// signals as the text of a value change dump (VCD, IEEE 1364-2005 clause 18).
// The text is empty when the last step of the replay does not make `bad` 1:
// such a waveform would not show the reported failure.
//
// `testbench`, when given, receives a SystemVerilog module that replays the
// same trace on the source design, for a simulator: it drives the inputs
// step by step, starts the registers at their first values, records every
// signal of the design and tells whether the registers end as in the trace.
// It stays empty when the top design has no name a source can have.
std::string buildVcd(const SequentialDesignModel& model,
                     const KInductionResult::CounterexampleWitness& witness,
                     const WaveformRequest& request,
                     std::string* testbench = nullptr);

}  // namespace KEPLER_FORMAL::SEC
