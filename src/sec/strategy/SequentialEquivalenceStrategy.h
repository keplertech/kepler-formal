// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <unordered_set>
#include <vector>

#include "../../config/Config.h"
#include "../../utils/DesignBoundary.h"
#include "export/Btor2ExportOptions.h"
#include "kinduction/KInductionEngine.h"
#include "proof/InternalRelations.h"

namespace naja::NL {
class SNLDesign;
}

namespace KEPLER_FORMAL::SEC {

enum class SecEngine {
  KInduction,
  Imc,
  Pdr,
  // Searches for a difference up to the bound and proves nothing. Offered for
  // property checking only.
  Bmc,
};

enum class SecEncoding {
  Binary,
  DualRailSteady,
};

enum class SequentialEquivalenceStatus {
  Equivalent,
  PartiallyProved,
  Different,
  Inconclusive,
  Unsupported,
  Exported,
};

struct SecResetPortSpec {
  std::string name;
  bool activeValue = true;
};

struct SecResetSpec {
  size_t cycles = 0;
  std::vector<SecResetPortSpec> ports;
  // The clocks that run in the reset. Without a name the clock runs if the
  // designs have only one.
  std::vector<std::string> clocks;
  // The solver queries that the search for a known 0 against a known 1 after the
  // reset may take for each output that is not proved. 0 sets no limit.
  size_t searchQueryLimit = 20000;

  bool enabled() const {
    return cycles != 0 && !ports.empty();
  }
};

struct ExtractedBoundaryReportEntry {  // LCOV_EXCL_LINE
  std::string design;
  std::string signal;
  std::vector<std::string> roles;
  std::string connectivitySkip;
};

struct SequentialEquivalenceUnprovenOutput { // LCOV_EXCL_LINE
  size_t index = 0;
  std::string name;
};

struct SequentialEquivalenceProofProgress { // LCOV_EXCL_LINE
  std::string engineLabel;
  size_t provenOutputs = 0;
  size_t totalOutputs = 0;
  std::vector<SequentialEquivalenceUnprovenOutput> unprovenOutputs;
};

// The registers of one design without a known value where the comparison starts.
struct SequentialEquivalenceUnknownState {  // LCOV_EXCL_LINE
  size_t unknownBits = 0;
  size_t stateBits = 0;
  // The first few of them, by name.
  std::vector<std::string> examples;
};

// What the declared start values, or the declared reset, leave unknown
// (StartState.h).
struct SequentialEquivalenceResetReport {  // LCOV_EXCL_LINE
  // Zero when no reset window was given.
  size_t resetCycles = 0;
  // The clocks that ran in the reset, and the clocks of the registers.
  std::vector<std::string> runningClocks;
  std::vector<std::string> clocks;
  std::array<SequentialEquivalenceUnknownState, 2> unknownState;

  bool leavesUnknownState() const {
    return unknownState[0].unknownBits != 0 || unknownState[1].unknownBits != 0;
  }
};

struct SequentialEquivalenceResult {  // LCOV_EXCL_LINE
  SequentialEquivalenceStatus status = SequentialEquivalenceStatus::Unsupported;
  size_t bound = 0;
  std::string reason;
  // Inconclusive because the engine reached max_k: no difference within
  // `bound` steps.
  bool reachedMaxK = false;
  // Inconclusive, and no difference within this many steps, when the engine
  // tells.
  std::optional<size_t> searchedSteps;
  // On how many outputs the engine used up its solver queries. After a declared
  // reset this is the search for a difference on the outputs that are not
  // compared, and the limit that it had.
  size_t outputsAtQueryLimit = 0;
  size_t searchQueryLimit = 0;
  size_t coveredOutputs = 0;
  size_t totalOutputs = 0;
  std::optional<SequentialEquivalenceProofProgress> proofProgress;
  std::vector<std::string> skippedObservedOutputs;
  std::vector<std::string> multiClockDomainSkippedOutputs;
  std::vector<std::string> opaqueCellSkippedOutputs;
  std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports;
  SequentialEquivalenceResetReport resetReport;
  // The outputs that are not proved as they can be unknown, in either design: a
  // register behind them has no known value where the comparison starts. A
  // difference may hide behind the unknown values.
  std::vector<std::string> outputsNotCompared;
  // The outputs proved by comparing the logic between matching registers, for
  // every state of the registers (CombinationalCheck.h). They are among the
  // covered and the proved ones.
  std::vector<std::string> outputsProvedCombinationally;
  std::optional<KInductionResult::CounterexampleWitness> witness;
  // With a difference, when a waveform was asked for: the counterexample
  // replayed on the two designs as a value change dump, and a SystemVerilog
  // testbench that replays it on the two source designs. Each is empty when
  // it could not be written.
  std::string waveform;
  std::string testbench;

  double outputCoveragePercent() const {
    if (totalOutputs == 0) {
      // LCOV_EXCL_START
      return 0.0;
      // LCOV_EXCL_STOP
    }
    return (100.0 * static_cast<double>(coveredOutputs)) /
           static_cast<double>(totalOutputs);
  }

  // What the log says about the outputs above, a line each; empty when there
  // are none.
  std::vector<std::string> unknownOutputLines() const;
  // The same for outputsProvedCombinationally: which they are, and what such a
  // proof says.
  std::vector<std::string> combinationalProofLines() const;
  // `reason` with those lines.
  std::string fullReason() const;
};

struct SequentialDesignModel;

// Builds a combined SEC problem from two sequential designs and discharges it
// with the selected SEC proof engine over the extracted transition system.
class SequentialEquivalenceStrategy {
 public:
  SequentialEquivalenceStrategy(
      naja::NL::SNLDesign* top0,
      naja::NL::SNLDesign* top1,
      KEPLER_FORMAL::Config::SolverType solverType =
          KEPLER_FORMAL::Config::getSolverType(),
      SecEngine secEngine = SecEngine::Pdr,
      SecEncoding encoding = SecEncoding::DualRailSteady,
      SecResetSpec resetSpec = {},
      Btor2ExportOptions exportOptions = {});

  SequentialEquivalenceResult run(size_t maxK) const;
  void setCompleteCounterexample(bool enabled) {
    completeCounterexample_ = enabled;
  }
  // Asks for the counterexample of a difference as a waveform of the two
  // designs.
  void setWaveform(bool enabled) { waveform_ = enabled; }
  void setBoundaryPairs(const BoundaryPairs& pairs) { boundaryPairs_ = pairs; }
  void setInternalRelationOptions(InternalRelationOptions options) {
    internalRelationOptions_ = options;
  }
  // Gives a PDR run at most `queries` predecessor queries: a run that uses
  // them up ends inconclusive. 0 sets no limit.
  void setPdrQueryLimit(size_t queries) { pdrQueryLimit_ = queries; }
  // Whether a PDR run that finds a difference also builds the trace to it, a
  // search of its own without a limit.
  void setPdrTrace(bool enabled) { pdrTrace_ = enabled; }
  // Compares the outputs only at the rising edges of the top input `clock`, and
  // not in every step. Empty for every step.
  void setComparedClock(std::string clock) { comparedClock_ = std::move(clock); }
  SequentialEquivalenceResult runExtractedModels(
      const SequentialDesignModel& model0,
      const SequentialDesignModel& model1,
      size_t maxK) const;
  // The second stage alone: the two models compared in every step from their
  // initial states. A property check, whose state bits all have an initial
  // value, uses it directly.
  SequentialEquivalenceResult compareFromInitialStates(
      const SequentialDesignModel& model0,
      const SequentialDesignModel& model1,
      size_t maxK) const;

 private:
  naja::NL::SNLDesign* top0_;
  naja::NL::SNLDesign* top1_;
  KEPLER_FORMAL::Config::SolverType solverType_;
  SecEngine secEngine_;
  SecEncoding encoding_;
  SecResetSpec resetSpec_;
  Btor2ExportOptions exportOptions_;
  BoundaryPairs boundaryPairs_;
  bool completeCounterexample_ = false;
  bool waveform_ = false;
  InternalRelationOptions internalRelationOptions_;
  // The names of the only outputs to compare; empty for all of them.
  std::unordered_set<std::string> comparedOutputs_;
  size_t pdrQueryLimit_ = 0;
  bool pdrTrace_ = true;
  std::string comparedClock_;
};

namespace detail {

SequentialEquivalenceProofProgress buildSecEngineProofProgress(
    const std::string& engineLabel,
    const std::vector<std::string>& observedOutputNames,
    size_t totalOutputCount,
    size_t provenOutputCount);

std::vector<std::string> buildSecEngineProofProgressDiagLines(
    const std::string& engineLabel,
    const std::vector<std::string>& observedOutputNames,
    size_t totalOutputCount,
    size_t provenOutputCount);

}  // namespace detail

}  // namespace KEPLER_FORMAL::SEC
