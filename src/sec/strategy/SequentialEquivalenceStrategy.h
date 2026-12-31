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

// The state bits of one design that a dual-rail proof may still hold as X when
// the outputs are first compared.
struct SequentialEquivalenceUnknownState {  // LCOV_EXCL_LINE
  size_t unknownBits = 0;
  size_t stateBits = 0;
  // The first few of them, by name.
  std::vector<std::string> examples;
};

// What a dual-rail proof starts from. The proof takes every state bit at its
// boot value, X where the design gives none, through the reset window; a bit
// the window cannot reach with a value stays X. Empty in the binary encoding,
// which skips the outputs reading such state.
struct SequentialEquivalenceResetReport {  // LCOV_EXCL_LINE
  // Zero when no reset window was given.
  size_t resetCycles = 0;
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
  size_t coveredOutputs = 0;
  size_t totalOutputs = 0;
  std::optional<SequentialEquivalenceProofProgress> proofProgress;
  std::vector<std::string> skippedObservedOutputs;
  std::vector<std::string> multiClockDomainSkippedOutputs;
  std::vector<std::string> opaqueCellSkippedOutputs;
  std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports;
  SequentialEquivalenceResetReport resetReport;
  // The length of the longest input sequence that the comparison starts after.
  // Nothing before the end of the sequence is compared.
  size_t startUpSteps = 0;
  // The outputs without a known 0 against a known 1 for which no input
  // sequence was found that gives every register behind them a known value in
  // both designs. They are not among the proved ones: a difference may hide
  // behind the unknown values.
  std::vector<std::string> outputsWithoutStartUp;
  // The proved outputs that read registers without a known value after the
  // reset. An input sequence that gives these one exists; before it the
  // outputs can be X, and X values were not compared.
  std::vector<std::string> outputsThatCanBeUnknown;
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
