// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <array>
#include <string>
#include <vector>

#include "RunResult.h"
#include "Config.h"
#include "DesignBoundary.h"
#include "property/PropertyCheckStrategy.h"
#include "strategy/SequentialEquivalenceStrategy.h"

namespace KEPLER_FORMAL {

enum class BorrowedVerificationMode { LEC, SEC };

// File loading, preprocessing, compact mode and scope cleaning deliberately
// have no representation here: none may take ownership of a borrowed design.
// The SEC proof controls (engine, encoding, bound, internal relations, latch
// models, reset bootstrap and BTOR2 export) match the standalone CLI's.
struct BorrowedDesignOptions {
  BorrowedVerificationMode mode = BorrowedVerificationMode::LEC;
  Config::SolverType solver = Config::SolverType::KISSAT;
  size_t maxK = 32;
  SEC::SecEngine secEngine = SEC::SecEngine::Pdr;
  SEC::SecEncoding secEncoding = SEC::SecEncoding::DualRailSteady;
  SEC::InternalRelationOptions internalRelationOptions;
  // SEC latch models; see Config::setSecLatchAbstraction and
  // Config::setSecDataLatchModel. The call restores the caller's settings.
  bool latchAbstraction = true;
  bool dataLatchModel = true;
  // See Config::setSecMemoryBitLimit. The call restores the caller's setting.
  size_t memoryBitLimit = Config::kDefaultSecMemoryBitLimit;
  // SEC compares the outputs only at the rising edges of this clock; empty: in
  // every step.
  std::string comparedClock;
  // SEC reset bootstrap: cycles and ports are given together. A spec with
  // only one of the two is rejected instead of silently ignored.
  SEC::SecResetSpec secReset;
  // SEC BTOR2 export of the prepared obligation before solving; dumpOnly
  // returns RunStatus::Exported without running the proof engine.
  SEC::Btor2ExportOptions btor2Export;
  bool allowBoundaryMismatch = false;
  bool reportSkippedOutputs = false;
  // See Config::setIgnoreUnconnectedPorts. The call restores the caller's
  // setting.
  bool ignoreUnconnectedPorts = false;
  std::string logFile;
  std::string logLevel;
  BoundaryPairs setAsBoundary;
  // LEC: the CNF of the whole comparison, and the folder of one CNF per
  // output. Empty: none.
  std::string cnfExportPath;
  std::string poCnfExportPath;
  // The files the standalone program writes about a run. The counterexample
  // report of a difference; its schematic trace, which is that report with
  // the schematic items (under cex/ of the run folder for SEC, in the current
  // folder for LEC); for SEC, the run folder with results.json and the
  // waveform of a difference. Empty or false: none.
  std::string cexReportPath;
  bool exportSchematicTrace = false;
  std::string outputDirectory;
  // The files each design was loaded from, for the report and for the script
  // that replays a difference.
  std::array<std::vector<std::string>, 2> sources;
};

// The difference a comparison found. LEC fills the outputs only when a
// counterexample file was asked for.
struct BorrowedCounterexample {
  std::vector<SEC::KInductionResult::SignalMismatch> mismatches;
  // SEC: the trace as a waveform of the two designs, and a testbench that
  // replays it on their sources. Each is empty when it could not be made.
  std::string waveform;
  std::string testbench;
};

// Verify two live designs in the current Naja universe, without cloning,
// serializing, deleting or editing their netlists. The binding must validate
// runtime identity and retain the design wrappers; the caller must prevent
// concurrent Naja access (including reads/reset) for the synchronous call. This entry
// point is serialized and non-reentrant, but does not lock arbitrary Naja APIs.
// Temporary DNL, ordering IDs, top selections and expression caches are scoped
// to this call. Engine errors are returned as Error/exitCode=4 with a reason.
int verifyBorrowedDesigns(naja::NL::SNLDesign* design0,
                         naja::NL::SNLDesign* design1,
                         const BorrowedDesignOptions& options,
                         RunResult& result,
                         BorrowedCounterexample* counterexample = nullptr);

// Property checking of one design, with the controls of the standalone
// program's property mode.
struct BorrowedPropertyOptions {
  Config::SolverType solver = Config::SolverType::KISSAT;
  size_t maxK = 32;
  // The bound in cycles after the reset, used instead of maxK. 0: not given.
  size_t maxCycles = 0;
  SEC::SecEngine engine = SEC::SecEngine::Pdr;
  // Solver queries that PDR gives each search of the vacuity check; 0 sets
  // no limit.
  size_t vacuityQueryLimit =
      SEC::PropertyCheckStrategy::kDefaultVacuityQueryLimit;
  // Reset sequence held before the properties are checked: cycles and ports
  // are given together.
  SEC::SecResetSpec reset;
  // Run folder (run.log, results.json, one folder per failed property) and
  // folder of waveform copies. Empty: none is written.
  std::string outputDirectory;
  std::string waveformDirectory;
  // The files the design was loaded from, for the replay script.
  std::vector<std::string> sources;
  // Empty with a run folder: run.log of that folder.
  std::string logFile;
  std::string logLevel;
};

// True: every build of the extension reads the captured assertions.
bool propertyCheckingAvailable();

// Check the assert, assume and cover statements of a design that NajaEDA
// loaded from SystemVerilog with its assertions preserved and its parsed form
// kept. Same contract as verifyBorrowedDesigns: the netlist is not edited, the
// call is serialized and non-reentrant, and the caller's Naja selections are
// restored. `properties` holds one entry per statement, with the waveform and
// the replay testbench of a failed one; `result` holds the overall status, the
// counts and the exit code the standalone program would return.
int checkBorrowedProperties(naja::NL::SNLDesign* design,
                            const BorrowedPropertyOptions& options,
                            SEC::PropertyCheckResult& properties,
                            RunResult& result);

}  // namespace KEPLER_FORMAL
