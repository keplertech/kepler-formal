// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "BoolExpr.h"
#include "kinduction/KInductionEngine.h"
#include "model/SequentialDesignModel.h"

namespace naja::NL {
class SNLDesign;
}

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
  // input of the top design in every step, it gives a register its first
  // value, and it compares an output with the trace in the last step. A free
  // signal is one inside the design that nothing drives: the replay sets it
  // in every step, by its path.
  enum class Role { Shown, Input, Register, Output, Free };
  Role role = Role::Shown;
  // Range the source declares for the vector of the bit: {7, 0} for
  // "[7:0]".
  std::optional<std::pair<int, int>> range;
  // A clock of a design with several clocks: its formula gives its level in
  // each step, and the waveform also shows its level after the last step,
  // the edge that samples that step. A replay drives it before the other
  // inputs, so that an edge samples the inputs of the step it ends.
  bool clockLevel = false;
  // A clock whose edges the trace chooses: it rises only in the steps where
  // its formula is 1.
  bool edge = false;
  // Such a clock whose levels the trace chooses instead: at the sampling time
  // of a step it takes the value of its formula in that step. Before the
  // first one it has this level.
  std::optional<bool> level;
};

// A port of the top design as a signal. A scalar port is reported as its bit
// 0 and is named without it here; a bit of a bus port gets the range the
// source declares. Without a top design the name stays as it is reported.
WaveformSignal portSignal(const naja::NL::SNLDesign* top,
                          std::string name,
                          BoolExpr* value);

// A state bit of the model as a signal, under the name of its output net when
// that net is named: this is the name an RTL register has in the source.
WaveformSignal registerSignal(const SequentialDesignModel& model,
                              const SignalKey& key,
                              BoolExpr* value);

struct WaveformRequest {
  // Scope that holds every signal: the name of the top design.
  std::string top;
  std::vector<WaveformSignal> signals;
  // The trace is expected to end in a step where this formula is 1.
  BoolExpr* bad = nullptr;
  // First lines of the header comment.
  std::vector<std::string> comment;
  // Something is sampled on the falling clock edge, which ends a step: a
  // replay changes the inputs after that edge and runs past the last one.
  bool fallingEdge = false;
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

// The two designs of a comparison and what a waveform of both needs.
struct ComparisonWaveformRequest {
  struct Design {
    const SequentialDesignModel* model = nullptr;
    // Gives the name of the top module and the declared shape of its ports.
    // Null when the elaborated design is gone: no testbench is written then.
    const naja::NL::SNLDesign* top = nullptr;
  };
  std::array<Design, 2> designs;
  // The compared outputs, by the name a difference is reported under.
  std::vector<std::string> comparedOutputs;
  // The reset ports and the value that holds each of them active. They are
  // active through the reset steps of a trace and released after them.
  std::vector<std::pair<std::string, bool>> resetPorts;
};

// Replays the counterexample of a comparison on the two designs, each from
// its own initial state and both with the input values of the trace, and
// returns the inputs, the registers and the outputs of the two as one value
// change dump, under the scopes `design1` and `design2`. A register the
// design gives no first value starts unknown, and values are computed by
// three-valued simulation: an unknown value is written as `x`. The reset
// steps of the trace come first. The text is empty when the last step of the
// replay does not show the reported difference.
//
// `testbench`, when given, receives a SystemVerilog testbench that replays
// the same trace on the two source designs, as for buildVcd, and also
// compares the outputs with the trace in the last step. Each design is
// expected in a library of its own, `design1` and `design2`, so that the two
// may use the same module names. It stays empty when an input of a model is
// not a port of its top design.
std::string buildComparisonVcd(
    const ComparisonWaveformRequest& request,
    const KInductionResult::CounterexampleWitness& witness,
    std::string* testbench = nullptr);

}  // namespace KEPLER_FORMAL::SEC
