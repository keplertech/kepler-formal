// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "KeplerBorrowedDesigns.h"
#include "KeplerNajaState.h"

#include <filesystem>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "BoolExprCache.h"
#include "CExReport.h"
#include "DNL.h"
#include "KeplerFormalUtils.h"
#include "MiterStrategy.h"
#include "RunReport.h"
#include "NLDB.h"
#include "NLUniverse.h"
#include "SNLBitTerm.h"
#include "SNLDesign.h"
#include "SNLInstance.h"
#include "Tree2BoolExpr.h"
#include "DnlLifetime.h"
#include "NLDB0.h"
#include "property/SvaPropertyTranslator.h"

#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/spdlog.h>

namespace KEPLER_FORMAL {
namespace {

// One borrowed run at a time, whichever entry point starts it.
std::mutex runMutex;
thread_local bool runInProgress = false;
struct ReentrancyGuard {
  ReentrancyGuard() { runInProgress = true; }
  ~ReentrancyGuard() { runInProgress = false; }
};

// NLUniverse::setTopDesign also changes the owning DB's top selection. Save
// those selections separately, including absent tops and an absent top DB.
class BorrowedNajaState {
 public:
  BorrowedNajaState(naja::NL::NLUniverse* universe,
                    naja::NL::SNLDesign* first,
                    naja::NL::SNLDesign* second)
      : universe_(universe), topDB_(universe->getTopDB()) {
    for (auto* db : universe->getDBs()) {
      dbTops_.emplace_back(db, db->getTopDesign());
    }
    std::unordered_set<naja::NL::SNLDesign*> visited;
    std::vector<naja::NL::SNLDesign*> pending{first, second};
    while (!pending.empty()) {
      auto* design = pending.back();
      pending.pop_back();
      if (!visited.insert(design).second) {
        continue;
      }
      for (auto* term : design->getBitTerms()) {
        termOrderIDs_.emplace_back(term, term->getOrderID());
      }
      for (auto* instance : design->getInstances()) {
        instanceOrderIDs_.emplace_back(instance, instance->getOrderID());
        pending.push_back(instance->getModel());
      }
    }
    // The exchange does not lazily construct a graph, unlike DNL::get(). Do
    // this last so allocation failures above leave the caller untouched.
    dnl_ = exchangeNajaDNL(nullptr);
  }

  ~BorrowedNajaState() {
    KEPLER_FORMAL::destroyDnl();
    for (const auto& entry : termOrderIDs_) {
      entry.first->setOrderID(entry.second);
    }
    for (const auto& entry : instanceOrderIDs_) {
      entry.first->setOrderID(entry.second);
    }
    for (const auto& entry : dbTops_) {
      entry.first->setTopDesign(entry.second);
    }
    universe_->setTopDB(topDB_);
    exchangeNajaDNL(dnl_);
  }

  BorrowedNajaState(const BorrowedNajaState&) = delete;
  BorrowedNajaState& operator=(const BorrowedNajaState&) = delete;

 private:
  naja::NL::NLUniverse* universe_;
  naja::NL::NLDB* topDB_;
  naja::DNL::DNLFull* dnl_ = nullptr;
  std::vector<std::pair<naja::NL::NLDB*, naja::NL::SNLDesign*>> dbTops_;
  std::vector<std::pair<naja::NL::SNLBitTerm*, naja::NL::NLID::DesignObjectID>>
      termOrderIDs_;
  std::vector<std::pair<naja::NL::SNLInstance*, naja::NL::NLID::DesignObjectID>>
      instanceOrderIDs_;
};

class BorrowedExpressionState {
 public:
  BorrowedExpressionState() {
    previousIsoExpressions_.swap(Tree2BoolExpr::iso2boolExpr_);
  }
  ~BorrowedExpressionState() {
    Tree2BoolExpr::iso2boolExpr_.clear();
    previousIsoExpressions_.swap(Tree2BoolExpr::iso2boolExpr_);
  }

 private:
  BoolExprCache::ScopedContext expressions_;
  decltype(Tree2BoolExpr::iso2boolExpr_) previousIsoExpressions_;
};

class BorrowedRunState {
 public:
  BorrowedRunState()
      : solver_(Config::getSolverType()),
        reportSkipped_(Config::getReportSkippedPOs()),
        ignoreUnconnectedPorts_(Config::getIgnoreUnconnectedPorts()),
        latchAbstraction_(Config::getSecLatchAbstraction()),
        dataLatchModel_(Config::getSecDataLatchModel()),
        memoryBitLimit_(Config::getSecMemoryBitLimit()),
        defaultLogger_(spdlog::default_logger()),
        borrowedLogger_(spdlog::get("kepler_formal_borrowed_logger")),
        miterLogger_(spdlog::get("miter_logger")),
        fallbackLogger_(spdlog::get("miter_logger_fallback")),
        miterLogFile_(MiterStrategy::logFileName_) {}

  ~BorrowedRunState() {
    MiterStrategy::cleanupProcessState();
    MiterStrategy::logFileName_ = std::move(miterLogFile_);
    Config::setSolverType(solver_);
    Config::setReportSkippedPOs(reportSkipped_);
    Config::setIgnoreUnconnectedPorts(ignoreUnconnectedPorts_);
    Config::setSecLatchAbstraction(latchAbstraction_);
    Config::setSecDataLatchModel(dataLatchModel_);
    Config::setSecMemoryBitLimit(memoryBitLimit_);
    restoreLogger("miter_logger", miterLogger_);
    restoreLogger("miter_logger_fallback", fallbackLogger_);
    // set_default_logger also registers its logger by name. Restoring only
    // the default pointer would retain our file sink and lock its log on Windows.
    restoreLogger("kepler_formal_borrowed_logger", borrowedLogger_);
    spdlog::set_default_logger(defaultLogger_);
  }

 private:
  static void restoreLogger(const char* name,
                            const std::shared_ptr<spdlog::logger>& previous) {
    if (spdlog::get(name) != previous) {
      spdlog::drop(name);
      if (previous) {
        spdlog::register_logger(previous);
      }
    }
  }

  Config::SolverType solver_;
  bool reportSkipped_;
  bool ignoreUnconnectedPorts_;
  bool latchAbstraction_;
  bool dataLatchModel_;
  size_t memoryBitLimit_;
  std::shared_ptr<spdlog::logger> defaultLogger_;
  std::shared_ptr<spdlog::logger> borrowedLogger_;
  std::shared_ptr<spdlog::logger> miterLogger_;
  std::shared_ptr<spdlog::logger> fallbackLogger_;
  std::string miterLogFile_;
};

void validateResetSpec(const SEC::SecResetSpec& reset) {
  if (reset.cycles == 0 && reset.ports.empty() && reset.clocks.empty()) {
    return;
  }
  if (reset.cycles == 0) {
    throw std::invalid_argument("reset bootstrap cycles must be greater than zero");
  }
  if (reset.ports.empty()) {
    throw std::invalid_argument("reset bootstrap must list at least one reset port");
  }
  std::unordered_set<std::string> names;
  for (const auto& port : reset.ports) {
    if (port.name.empty()) {
      throw std::invalid_argument("reset port name must not be empty");
    }
    if (!names.insert(port.name).second) {
      throw std::invalid_argument("duplicate reset port `" + port.name + "`");
    }
  }
  for (const auto& clock : reset.clocks) {
    if (clock.empty()) {
      throw std::invalid_argument("reset clock name must not be empty");
    }
    if (!names.insert(clock).second) {
      throw std::invalid_argument("duplicate reset clock `" + clock + "`");
    }
  }
}

// The property engine names an assertion without a label after its kind and
// line, in the netlist. The caller's design gets those instances back unnamed.
class BorrowedPropertyNames {
 public:
  explicit BorrowedPropertyNames(naja::NL::SNLDesign* top) {
    std::unordered_set<naja::NL::SNLDesign*> visited;
    std::vector<naja::NL::SNLDesign*> pending{top};
    while (!pending.empty()) {
      auto* design = pending.back();
      pending.pop_back();
      if (!visited.insert(design).second) {
        continue;
      }
      for (auto* instance : design->getInstances()) {
        auto* model = instance->getModel();
        if (instance->isUnnamed() && naja::NL::NLDB0::isFormalProperty(model)) {
          unnamed_.push_back(instance);
        }
        pending.push_back(model);
      }
    }
  }

  ~BorrowedPropertyNames() {
    for (auto* instance : unnamed_) {
      instance->setName(naja::NL::NLName());
    }
  }

  BorrowedPropertyNames(const BorrowedPropertyNames&) = delete;
  BorrowedPropertyNames& operator=(const BorrowedPropertyNames&) = delete;

 private:
  std::vector<naja::NL::SNLInstance*> unnamed_;
};

// Mirror the CLI's checks for the SEC-only controls so an inconsistent spec
// is reported instead of silently disabling the feature.
void validateOptions(const BorrowedDesignOptions& options) {
  const bool resetRequested =
      options.secReset.cycles != 0 || !options.secReset.ports.empty();
  const bool exportRequested =
      options.btor2Export.enabled() || options.btor2Export.dumpOnly;
  if (options.mode == BorrowedVerificationMode::LEC) {
    if (resetRequested) {
      throw std::invalid_argument("SEC reset bootstrap is only supported for SEC");
    }
    if (exportRequested) {
      throw std::invalid_argument("BTOR2 export is only supported for SEC");
    }
    if (!options.outputDirectory.empty()) {
      throw std::invalid_argument("The run folder is only supported for SEC");
    }
    return;
  }
  validateResetSpec(options.secReset);
  if (!options.cnfExportPath.empty() || !options.poCnfExportPath.empty()) {
    throw std::invalid_argument("CNF export is only supported for LEC");
  }
  if (options.exportSchematicTrace && options.outputDirectory.empty()) {
    throw std::invalid_argument(
        "The schematic trace of a SEC difference needs the run folder");
  }
  if (options.internalRelationOptions.signalCorrespondenceStep == 0) {
    throw std::invalid_argument(
        "the signal correspondence step must be at least 1");
  }
  if (options.btor2Export.dumpOnly && !options.btor2Export.enabled()) {
    throw std::invalid_argument("BTOR2 dump-only requires an export path");
  }
}

void configureLogger(const std::string& logFile, const std::string& logLevel,
                     RunResult& result) {
  std::vector<spdlog::sink_ptr> sinks;
  sinks.push_back(std::make_shared<spdlog::sinks::stdout_color_sink_mt>());
  if (!logFile.empty()) {
    const auto parent = std::filesystem::path(logFile).parent_path();
    if (!parent.empty()) {
      std::filesystem::create_directories(parent);
    }
    sinks.push_back(std::make_shared<spdlog::sinks::basic_file_sink_mt>(
        logFile, true));
    result.logFile = logFile;
  }
  auto logger = std::make_shared<spdlog::logger>(
      "kepler_formal_borrowed_logger", sinks.begin(), sinks.end());
  logger->set_level(logLevel == "debug" ? spdlog::level::debug
                                        : spdlog::level::info);
  logger->flush_on(spdlog::level::info);
  spdlog::set_default_logger(logger);
}

// Writes what was asked for about a difference: the counterexample report,
// and the schematic trace, the report with the schematic items, into
// `schematicFolder`.
void writeCounterexampleFiles(
    const BorrowedDesignOptions& options, const char* engine,
    const SEC::KInductionResult::CounterexampleWitness& witness,
    naja::NL::SNLDesign* reference, naja::NL::SNLDesign* candidate,
    const std::filesystem::path& schematicFolder) {
  CExReportOptions report;
  report.engine = engine;
  report.boundaries = options.setAsBoundary;
  report.resetCycles = options.secReset.cycles;
  for (const auto& port : options.secReset.ports) {
    report.resetPorts.emplace_back(port.name, port.activeValue);
  }
  for (size_t side = 0; side < 2; ++side) {
    report.designs[side].format = "naja_design";
    report.designs[side].files = options.sources[side];
  }
  if (!options.cexReportPath.empty()) {
    report.path = options.cexReportPath;
    writeCExReport(report, witness, reference, candidate);
  }
  if (options.exportSchematicTrace) {
    report.path = schematicFolder / "schematic_trace.json";
    report.schematicItems = true;
    writeCExReport(report, witness, reference, candidate);
  }
}

void assignSecResult(const SEC::SequentialEquivalenceResult& proof,
                     RunResult& result) {
  result.bound = proof.bound;
  result.reason = proof.fullReason();
  result.coveredOutputs = proof.coveredOutputs;
  result.totalOutputs = proof.totalOutputs;
  result.skippedObservedOutputs = proof.skippedObservedOutputs;
  if (proof.proofProgress) {
    result.provenOutputs = proof.proofProgress->provenOutputs;
    for (const auto& output : proof.proofProgress->unprovenOutputs) {
      result.unprovenOutputs.push_back(output.name);
    }
  } else if (proof.status == SEC::SequentialEquivalenceStatus::Equivalent ||
             proof.status == SEC::SequentialEquivalenceStatus::PartiallyProved) {
    result.provenOutputs = proof.coveredOutputs;
  }
  result.unprovenOutputs.insert(result.unprovenOutputs.end(),
                                proof.outputsNotCompared.begin(),
                                proof.outputsNotCompared.end());
  switch (proof.status) {
    case SEC::SequentialEquivalenceStatus::Exported:
      result.status = RunStatus::Exported;
      result.exitCode = kExportedExitCode;
      break;
    case SEC::SequentialEquivalenceStatus::Equivalent:
      result.status = RunStatus::Equivalent;
      result.exitCode = kSecProvedExitCode;
      break;
    case SEC::SequentialEquivalenceStatus::PartiallyProved:
      result.status = RunStatus::PartiallyProved;
      result.exitCode = kSecPartiallyProvedExitCode;
      break;
    case SEC::SequentialEquivalenceStatus::Different:
      result.status = RunStatus::Different;
      result.exitCode = kSecCounterexampleExitCode;
      break;
    case SEC::SequentialEquivalenceStatus::Inconclusive:
      result.status = RunStatus::Inconclusive;
      result.exitCode = kSecInconclusiveExitCode;
      break;
    case SEC::SequentialEquivalenceStatus::Unsupported:
      result.status = RunStatus::Unsupported;
      result.exitCode = kUnsupportedExitCode;
      break;
  }
}

}  // namespace

int verifyBorrowedDesigns(naja::NL::SNLDesign* design0,
                         naja::NL::SNLDesign* design1,
                         const BorrowedDesignOptions& options,
                         RunResult& result,
                         BorrowedCounterexample* counterexample) {
  result = RunResult{};
  if (counterexample != nullptr) {
    *counterexample = BorrowedCounterexample{};
  }
  result.inputFormat = "naja_design";
  result.verification = options.mode == BorrowedVerificationMode::SEC ? "sec" : "lec";
  if (runInProgress) {
    result.reason = "Borrowed-design verification is not reentrant";
    return result.exitCode;
  }
  ReentrancyGuard reentrancyGuard;
  std::lock_guard<std::mutex> lock(runMutex);

  try {
    validateOptions(options);
    auto* universe = naja::NL::NLUniverse::get();
    if (!universe || !design0 || !design1) {
      throw std::invalid_argument("Borrowed designs need a live Naja universe and two live designs");
    }
    for (auto* design : {design0, design1}) {
      if (universe->getSNLDesign(design->getReference()) != design) {
        throw std::invalid_argument("Borrowed design does not belong to the active Naja runtime");
      }
    }
    BorrowedNajaState najaState(universe, design0, design1);
    Config::ScopedVerificationContext verificationContext;
    BorrowedExpressionState expressionState;
    BorrowedRunState runState;
    Config::setSolverType(options.solver);
    Config::setReportSkippedPOs(options.reportSkippedOutputs);
    Config::setIgnoreUnconnectedPorts(options.ignoreUnconnectedPorts);
    Config::setSecLatchAbstraction(options.latchAbstraction);
    Config::setSecDataLatchModel(options.dataLatchModel);
    Config::setSecMemoryBitLimit(options.memoryBitLimit);
    configureLogger(options.mode == BorrowedVerificationMode::SEC
                        ? options.logFile
                        : std::string(),
                    options.logLevel, result);
    // The report and the schematic trace are written from the same complete
    // counterexample.
    const bool counterexampleFiles =
        !options.cexReportPath.empty() || options.exportSchematicTrace;
    if (options.mode == BorrowedVerificationMode::SEC) {
      SEC::SequentialEquivalenceStrategy strategy(
          design0, design1, options.solver, options.secEngine, options.secEncoding,
          options.secReset, options.btor2Export);
      strategy.setInternalRelationOptions(options.internalRelationOptions);
      strategy.setComparedClock(options.comparedClock);
      strategy.setWaveform(true);
      strategy.setBoundaryPairs(options.setAsBoundary);
      strategy.setCompleteCounterexample(counterexampleFiles);
      const auto proof = strategy.run(options.maxK);
      assignSecResult(proof, result);
      const std::filesystem::path outputDirectory(options.outputDirectory);
      if (proof.status == SEC::SequentialEquivalenceStatus::Different) {
        if (counterexample != nullptr) {
          if (proof.witness) {
            counterexample->mismatches = proof.witness->outputMismatches;
          }
          counterexample->waveform = proof.waveform;
          counterexample->testbench = proof.testbench;
        }
        if (counterexampleFiles) {
          if (!proof.witness) {
            throw std::runtime_error(
                "SEC found a difference without a concrete report witness");
          }
          writeCounterexampleFiles(options, secEngineName(options.secEngine),
                                   *proof.witness, design0, design1,
                                   outputDirectory / "cex");
        }
      }
      if (!outputDirectory.empty()) {
        SecRunFolderOptions folder;
        folder.engine = options.secEngine;
        folder.encoding = options.secEncoding;
        folder.maxK = options.maxK;
        folder.exitCode = result.exitCode;
        folder.folder = outputDirectory;
        folder.schematicTrace = options.exportSchematicTrace;
        // The testbench holds the two designs: each is compiled from its
        // sources into a library of its own.
        folder.replayed =
            !options.sources[0].empty() && !options.sources[1].empty();
        for (size_t side = 0; folder.replayed && side < 2; ++side) {
          folder.replaySources += side == 0 ? " -work design1" : " -work design2";
          for (const auto& file : options.sources[side]) {
            folder.replaySources += " " + shellQuoted(file);
          }
        }
        std::string error;
        if (!writeSecRunFolder(proof, folder, error)) {
          throw std::runtime_error(error);
        }
      }
      for (const auto& warning : secIncompleteResetWarnings(proof.resetReport)) {
        SPDLOG_WARN("{}", warning);
      }
      if (!options.comparedClock.empty() && result.status != RunStatus::Unsupported) {
        SPDLOG_INFO("{}", secComparedClockLine(options.comparedClock));
      }
      for (const auto& line : proof.combinationalProofLines()) {
        SPDLOG_INFO("SEC: {}", line);
      }
      for (const auto& line : proof.unknownOutputLines()) {
        SPDLOG_WARN("SEC: {}", line);
      }
      if (result.status == RunStatus::Exported) {
        SPDLOG_INFO("SEC BTOR2 exported to {}; proof not run", options.btor2Export.path);
      }
      if (options.reportSkippedOutputs) {
        writeBoundaryTermsReport("boundary_terms.txt", proof.extractedBoundaryReports);
        writeMultiClockDomainSkippedOutputsReport(
            "skipped_multi_clock_domain_pos.txt", proof.multiClockDomainSkippedOutputs);
        writeOpaqueCellSkippedOutputsReport(
            "skipped_opaque_cells_pos.txt", proof.opaqueCellSkippedOutputs);
      }
      SPDLOG_INFO("Borrowed SEC result: {} at k = {} ({}/{} outputs covered)",
                  runStatusName(result.status), result.bound,
                  result.coveredOutputs, result.totalOutputs);
      if (!proof.reason.empty()) {
        SPDLOG_INFO("{}", proof.reason);
      }
    } else {
      MiterStrategy strategy(design0, design1, options.logFile);
      strategy.setAllowBoundaryMismatch(options.allowBoundaryMismatch);
      strategy.setBoundaryPairs(options.setAsBoundary);
      // The engine only logs a CNF it could not write: make the folders here,
      // so a path that cannot exist ends the call as an error.
      if (!options.cnfExportPath.empty()) {
        const auto parent =
            std::filesystem::path(options.cnfExportPath).parent_path();
        if (!parent.empty()) {
          std::filesystem::create_directories(parent);
        }
        strategy.setCnfDump(true, options.cnfExportPath);
      }
      if (!options.poCnfExportPath.empty()) {
        std::filesystem::create_directories(options.poCnfExportPath);
        strategy.setPoCnfDump(true, options.poCnfExportPath);
      }
      strategy.setCollectCounterexample(counterexampleFiles);
      strategy.init();
      result.logFile = MiterStrategy::getActualLogFileName();
      const bool equivalent = strategy.run(false);
      if (!equivalent && counterexampleFiles) {
        const auto& found = strategy.getCounterexample();
        if (!found) {
          throw std::runtime_error(
              "LEC found a difference without a concrete report witness");
        }
        SEC::KInductionResult::CounterexampleWitness witness;
        witness.inputTrace.push_back({0, {}});
        for (const auto& [signal, value] : found->inputs) {
          witness.inputTrace[0].assignments.push_back({signal, value});
        }
        for (const auto& mismatch : found->mismatches) {
          witness.outputMismatches.push_back(
              {mismatch.signal, mismatch.reference, mismatch.candidate});
        }
        if (counterexample != nullptr) {
          counterexample->mismatches = witness.outputMismatches;
        }
        // LEC has no run folder: its schematic trace goes to the current
        // folder, like its log.
        writeCounterexampleFiles(options, "lec", witness, design0, design1, {});
      }
      reportLecRun(equivalent, strategy.getComparedOutputs(),
                   strategy.getSkippedOutputs(), result);
    }
  } catch (const std::exception& error) {
    result.status = RunStatus::Error;
    result.exitCode = kErrorExitCode;
    result.reason = error.what();
  } catch (...) {
    result.status = RunStatus::Error;
    result.exitCode = kErrorExitCode;
    result.reason = "Unknown exception during borrowed-design verification";
  }
  return result.exitCode;
}

bool propertyCheckingAvailable() {
  return true;
}

int checkBorrowedProperties(naja::NL::SNLDesign* design,
                            const BorrowedPropertyOptions& options,
                            SEC::PropertyCheckResult& properties,
                            RunResult& result) {
  properties = SEC::PropertyCheckResult{};
  result = RunResult{};
  result.inputFormat = "naja_design";
  result.verification = "fpv";
  if (runInProgress) {
    result.reason = "Borrowed-design verification is not reentrant";
    return result.exitCode;
  }
  ReentrancyGuard reentrancyGuard;
  std::lock_guard<std::mutex> lock(runMutex);

  try {
    validateResetSpec(options.reset);
    auto* universe = naja::NL::NLUniverse::get();
    if (!universe || !design) {
      throw std::invalid_argument(
          "Property checking needs a Naja universe and a design of it");
    }
    if (universe->getSNLDesign(design->getReference()) != design) {
      throw std::invalid_argument("Borrowed design does not belong to the active Naja runtime");
    }
    const std::filesystem::path outputDirectory(options.outputDirectory);
    const std::filesystem::path waveformDirectory(options.waveformDirectory);
    for (const auto* directory : {&outputDirectory, &waveformDirectory}) {
      if (directory->empty()) {
        continue;
      }
      std::error_code ignored;
      std::filesystem::create_directories(*directory, ignored);
      if (!std::filesystem::is_directory(*directory, ignored)) {
        throw std::runtime_error("Cannot create the directory " +
                                 directory->string());
      }
    }
    BorrowedNajaState najaState(universe, design, design);
    BorrowedPropertyNames propertyNames(design);
    Config::ScopedVerificationContext verificationContext;
    BorrowedExpressionState expressionState;
    BorrowedRunState runState;
    Config::setSolverType(options.solver);
    configureLogger(options.logFile.empty() && !outputDirectory.empty()
                        ? (outputDirectory / "run.log").string()
                        : options.logFile,
                    options.logLevel, result);
    SPDLOG_INFO("Verification: fpv");
    if (options.maxCycles != 0) {
      SPDLOG_INFO("FPV max_cycles: {}", options.maxCycles);
    } else {
      SPDLOG_INFO("FPV max_k: {}", options.maxK);
    }
    SPDLOG_INFO("FPV engine: {}", secEngineName(options.engine));
    if (options.reset.enabled()) {
      SPDLOG_INFO("FPV reset: {} cycle(s)", options.reset.cycles);
      for (const auto& port : options.reset.ports) {
        SPDLOG_INFO("FPV reset port: {} active={}", port.name,
                    port.activeValue ? 1 : 0);
      }
    }
    // The standalone program checks the selected top design.
    universe->setTopDesign(design);
    SEC::PropertyCheckStrategy strategy(design, SEC::makeSvaPropertyTranslator(),
                                        options.solver, options.engine,
                                        options.reset);
    strategy.setWaveforms(true);
    strategy.setVacuityQueryLimit(options.vacuityQueryLimit);
    strategy.setMaxCycles(options.maxCycles);
    properties = strategy.run(options.maxK);
    PropertyRunReportOptions report;
    report.top = design->getName().getString();
    report.engine = options.engine;
    report.maxK = options.maxK;
    report.maxCycles = options.maxCycles;
    report.outputDirectory = outputDirectory;
    report.waveformDirectory = waveformDirectory;
    report.sources.assign(options.sources.begin(), options.sources.end());
    std::string error;
    if (!reportPropertyRun(properties, report, result, error)) {
      throw std::runtime_error(error);
    }
  } catch (const std::exception& error) {
    result.status = RunStatus::Error;
    result.exitCode = kErrorExitCode;
    result.reason = error.what();
  } catch (...) {
    result.status = RunStatus::Error;
    result.exitCode = kErrorExitCode;
    result.reason = "Unknown exception during property checking";
  }
  return result.exitCode;
}

}  // namespace KEPLER_FORMAL
