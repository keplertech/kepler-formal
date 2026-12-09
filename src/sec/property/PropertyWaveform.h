// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <string>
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
std::string buildVcd(const SequentialDesignModel& model,
                     const KInductionResult::CounterexampleWitness& witness,
                     const WaveformRequest& request);

}  // namespace KEPLER_FORMAL::SEC
