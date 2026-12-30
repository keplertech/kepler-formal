// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <unordered_set>
#include <vector>

#include "../../config/Config.h"
#include "BoolExpr.h"
#include "strategy/SequentialEquivalenceStrategy.h"

namespace naja::NL {
class NLObject;
class SNLDesign;
class SNLInstance;
}

namespace KEPLER_FORMAL::SEC {

enum class PropertyKind {
  Assert,
  Assume,  // also `restrict`
  Cover,
};

enum class PropertyStatus {
  Proved,        // assert: holds in every reachable step
  Failed,        // assert: a counterexample was found
  Covered,       // cover: a trace reaches it
  Unreachable,   // cover: proved impossible
  Assumed,       // assume: used as a constraint on every trace
  Inconclusive,  // neither a proof nor a trace within the bound
  Unsupported,   // outside the supported subset; never counted as proved
};

const char* propertyKindName(PropertyKind kind);
const char* propertyStatusName(PropertyStatus status);

struct PropertyResult {
  // Hierarchical path of the property from the top design.
  std::string name;
  // "file:line" when the frontend recorded it.
  std::string source;
  PropertyKind kind = PropertyKind::Assert;
  PropertyStatus status = PropertyStatus::Unsupported;
  // Proof bound, or the cycle of the failure or of the cover hit.
  size_t bound = 0;
  // For a proved assertion that is an implication: whether its left side
  // never matches, so that the proof says nothing about its right side. Also
  // true for any proved assertion that is disabled in every step. Empty when
  // neither applies or the question stays open.
  std::optional<bool> vacuous;
  // Reason for an unsupported or inconclusive result, or the input trace.
  std::string detail;
  // Counterexample of a failed assertion as the text of a VCD file. Filled on
  // request only.
  std::string waveform;
  // With the waveform: a SystemVerilog testbench that replays the same trace
  // on the source design.
  std::string testbench;
  // Name for the files of the property: the name with `/` made `.` and any
  // other character but letters, digits, `_`, `-` and `.` made `_`. Unique in
  // the result, also without regard to case.
  std::string fileName;
  // The variables that the action block of the statement writes. The block
  // is not run, so they keep the values the rest of the design gives them.
  std::vector<std::string> actionWrites;
  // The system tasks that come with a match of a sequence and are not run.
  std::vector<std::string> callsNotRun;
};

struct PropertyCheckResult {
  std::vector<PropertyResult> properties;
  // Non-empty when the design itself could not be modelled; no property was
  // checked in that case.
  std::string error;
  // Paths of the signals that nothing drives and that a property reads,
  // itself or through the logic of the design: each one was made an input of
  // the top.
  std::vector<std::string> freeSignals;

  size_t count(PropertyStatus status) const;
};

// What the strategy hands a translator for one captured property.
struct PropertyTranslationRequest {
  // The naja_formal_property instance that holds the property.
  const naja::NL::SNLInstance* instance = nullptr;
  // In place of an instance: a net, a port or a module of the design. The
  // translator then tells in `undriven` what the declaration says of a
  // signal that nothing drives.
  const naja::NL::NLObject* declaration = nullptr;
  // Value in the current step of every DATA bit of the instance, bit 0 first.
  std::vector<BoolExpr*> data;
  // Value `bit` had in the last earlier step where `enable` was 1. Each call
  // adds one history register that runs in every step, whatever the reset or
  // disable condition.
  std::function<BoolExpr*(BoolExpr* bit, BoolExpr* enable)> previous;
  // 1 in a step where a match of the sequence `expression` over `leaves`
  // ends, whenever it began. Each call adds one detector that runs in every
  // step, whatever the reset or disable condition. Returns null, with the
  // reason in `problem`, for a sequence outside the supported subset.
  std::function<BoolExpr*(const std::string& expression,
                          const std::vector<BoolExpr*>& leaves,
                          std::string& problem)>
      endpoint;
  // Set when the design has several clocks, so that a step is not one cycle
  // of a clock: 1 in a step that ends with a rising edge of `level`, a value
  // the property reads. `endless` tells whether that clock keeps running in
  // every trace. Returns null, with the reason in `problem`, for a signal
  // whose edges the model does not have.
  std::function<BoolExpr*(BoolExpr* level, bool& endless,
                          std::string& problem)>
      tick;
  // 1 in a step where `ticks` is 1 and `events` was 1 in a step since the
  // last earlier one where `ticks` was 1, this one included. Each call adds
  // one register that runs in every step, whatever the reset or disable
  // condition.
  std::function<BoolExpr*(BoolExpr* events, BoolExpr* ticks)> align;
  // The value `bit` has at the next tick of the global clock, or null with
  // `problem` set. `globalTicks` is 1 in a step that ends with a tick of
  // that clock, and the constant 1 when every step does. `endless`: whether
  // that clock keeps running in every trace.
  std::function<BoolExpr*(BoolExpr* bit, BoolExpr* globalTicks, bool endless,
                          std::string& problem)>
      future;
  // 1 in the first step of the trace, where the design is in its start
  // state. Null, with the reason in `problem`, when no property is checked
  // in that step.
  std::function<BoolExpr*(std::string& problem)> firstStep;
  // The same step, also when it is inside a reset window: a statement of an
  // initial procedure runs once, on the start state (IEEE 1800-2017, 9.2.1).
  // The property that reads it is then checked from that step on, through
  // the window. Not set: `firstStep` stands for it.
  std::function<BoolExpr*(std::string& problem)> startStep;
  // Whether `value` reads a latch whose own formula reads the clock input
  // `clock`, by variable: the latch may have been open in either half of the
  // cycle, and the clock is left free in the value.
  std::function<bool(size_t clock, BoolExpr* value)> clockIsSignal;
  // In a model of one clock: whether `value` reads a register that changes
  // with the level of the clock, between two of its edges.
  std::function<bool(BoolExpr* value)> followsClockLevel;
  // The variables that tell the first step and the reset window, which the
  // value of any signal may read.
  std::unordered_set<size_t> sequenceVars;
};

// A captured property reduced to logic over its DATA bits.
struct TranslatedProperty {
  // Signal whose rising edge advances the property. Null for an immediate
  // assertion of a block without a clock: it is evaluated in every step.
  BoolExpr* clock = nullptr;
  // An immediate assertion: the left side of an implication on top is then
  // what its block needs to reach it.
  bool immediate = false;
  // 1 disables the property in the current step.
  BoolExpr* disable = nullptr;
  // Temporal structure over the leaves, as PropertyExpression.h describes.
  std::string expression;
  std::vector<BoolExpr*> leaves;
  // Non-empty when the property cannot be translated; the rest is unused.
  std::string unsupportedReason;
  // The answer about a declaration. `Free`: a signal that nothing drives
  // has an unknown value, which is any value in every step, and so has each
  // output of a module without a body. `Constant`: the signal keeps the
  // value `constant`, bit 0 first.
  enum class Undriven { NotKnown, Free, Constant };
  Undriven undriven = Undriven::NotKnown;
  std::vector<bool> constant;
  // The property reads the ticks of another clock than its own, which a
  // model whose steps are the cycles of one clock does not have.
  bool severalClocks = false;
  // The variables that the action block of the statement writes.
  std::vector<std::string> actionWrites;
  // The system tasks that come with a match of a sequence and are not run.
  std::vector<std::string> callsNotRun;
  // No property but a definition: the value of the first DATA bit, a signal
  // that the design reads and that nothing drives. Null for a property.
  BoolExpr* defines = nullptr;
};

// A frontend captures a property without giving it a meaning. The translator
// supplies that meaning for the source language of the property.
using PropertyTranslator =
    std::function<TranslatedProperty(const PropertyTranslationRequest&)>;

// Checks the properties a frontend captured in the design as
// naja_formal_property instances. Each one is translated, compiled into a
// 1-bit signal plus monitor state and proved with the selected sequential
// engine.
//
// Model: one step is one rising edge of the single design clock, values are
// two-valued, and properties are checked from the first step after the reset
// window. Assumptions constrain every step of a trace up to and including the
// step under check.
class PropertyCheckStrategy {
 public:
  PropertyCheckStrategy(
      naja::NL::SNLDesign* top,
      PropertyTranslator translator,
      KEPLER_FORMAL::Config::SolverType solverType =
          KEPLER_FORMAL::Config::getSolverType(),
      SecEngine engine = SecEngine::Pdr,
      SecResetSpec resetSpec = {});

  // Asks for the counterexample of every failed assertion as a waveform.
  void setWaveforms(bool enabled) { waveforms_ = enabled; }

  // With PDR, first tries induction over at most `steps` steps on every
  // check. 0 leaves PDR alone.
  void setInductionSteps(size_t steps) { inductionSteps_ = steps; }

  // The vacuity check of a proved assertion is an extra: PDR gives each of
  // its searches at most `queries` solver queries, and a search that uses
  // them up leaves the vacuity not decided. 0 sets no limit.
  static constexpr size_t kDefaultVacuityQueryLimit = 100000;
  void setVacuityQueryLimit(size_t queries) { vacuityQueryLimit_ = queries; }

  // Searches the first `cycles` cycles after the reset window, counted as the
  // results print them, instead of the `maxK` steps of run(), which count the
  // window too. 0 leaves `maxK`.
  void setMaxCycles(size_t cycles) { maxCycles_ = cycles; }

  PropertyCheckResult run(size_t maxK) const;

 private:
  PropertyCheckResult check(size_t maxK) const;
  // With `severalClocksWanted` one step of the model is an instant at which
  // any clock may change, even in a design on one clock. With `only`, checks
  // the properties it marks and uses every assumption, and sets
  // `everyProperty` when the design has a second clock. With `wanted`, marks
  // there the properties that need several clocks in a design on one clock.
  // `clockInputs` names the top-level inputs that clock no register but a
  // property: with several clocks they are clocks of the model too. With
  // `delayEvery` every property reads its values one step late. Together with
  // `wanted`, `freeInputs` marks the properties that need inputs that may
  // change in any step. Without it, the inputs keep their value from one
  // falling edge of the one clock to the next, and `freeInputs` gets the
  // properties that are not checked for that reason.
  PropertyCheckResult check(size_t maxK,
                            bool severalClocksWanted,
                            const std::vector<bool>* only,
                            std::vector<bool>* wanted,
                            bool* everyProperty,
                            std::vector<std::string> clockInputs = {},
                            bool delayEvery = false,
                            std::vector<bool>* freeInputs = nullptr) const;

  naja::NL::SNLDesign* top_;
  PropertyTranslator translator_;
  KEPLER_FORMAL::Config::SolverType solverType_;
  SecEngine engine_;
  SecResetSpec resetSpec_;
  bool waveforms_ = false;
  size_t inductionSteps_ = 0;
  size_t maxCycles_ = 0;
  size_t vacuityQueryLimit_ = kDefaultVacuityQueryLimit;
};

}  // namespace KEPLER_FORMAL::SEC
