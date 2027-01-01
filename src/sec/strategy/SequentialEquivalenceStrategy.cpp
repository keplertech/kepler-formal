// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "strategy/SequentialEquivalenceStrategy.h"

#include "DnlLifetime.h"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#if defined(__APPLE__)
#include <malloc/malloc.h>
#elif defined(__GLIBC__)
#include <malloc.h>
#endif

#include "DNL.h"
#include "NLUniverse.h"
#include "SNLPath.h"
#include "common/BoolExprUtils.h"
#include "common/AlignedSignals.h"
#include "common/SecDiag.h"
#include "export/SecBtor2Exporter.h"
#include "imc/ExactInterpolantSynthesizer.h"
#include "imc/IMCEngine.h"
#include "kinduction/BaseCaseSolver.h"
#include "kinduction/KInductionEngine.h"
#include "kinduction/OutputBatching.h"
#include "kinduction/SatEncoding.h"
#include "model/ClockLevels.h"
#include "model/SequentialDesignModel.h"
#include "pdr/PDREngine.h"
#include "proof/CombinationalCheck.h"
#include "proof/DualRailEncoding.h"
#include "proof/SignalCorrespondence.h"
#include "proof/StartState.h"
#include "proof/TransitionExprResolver.h"
#include "property/PropertyWaveform.h"
#include "../../sat/SATSolverWrapper.h"

namespace KEPLER_FORMAL::SEC {

// Overall SEC strategy pipeline:
// 1. Extract both designs into the normalized sequential model used by SEC.
// 2. Align environment inputs and observed outputs by stable external names.
// 3. Certify optional internal relations before the selected engine proves outputs.
// 4. Remap both designs into one shared SAT symbol space.
// 5. Build F[0] from the extracted initial predicate.
// 6. Build the checked SEC property and the stronger proof invariant.
// 7. Hand the combined transition system to the selected top-level engine and
//    translate its result back into user-facing SEC diagnostics.

namespace {

void releasePdrBatchAllocatorPages() {
  // Recursive output batching destroys property-local PDR solvers between
  // ranges. Return their free allocator pages before the next exact range
  // starts so only the deliberately shared F[0] cache remains resident.
#if defined(__APPLE__)
  malloc_zone_pressure_relief(nullptr, 0);
#elif defined(__GLIBC__)
  malloc_trim(0);
#endif
}

std::string joinReasons(const std::vector<std::string>& reasons) {
  std::ostringstream oss;
  for (size_t i = 0; i < reasons.size(); ++i) {
    if (i) {
      oss << " | ";
    }
    oss << reasons[i];
  }
  return oss.str();
}

std::string describeMismatchedNames(const std::vector<std::string>& lhs,
                                    const std::vector<std::string>& rhs,
                                    const char* label) {
  std::ostringstream oss;
  oss << "Mismatched " << label << " sets";
  if (!lhs.empty()) {
    oss << " lhs=[";
    for (size_t i = 0; i < lhs.size(); ++i) {
      if (i) {
        oss << ", ";
      }
      oss << lhs[i];
    }
    oss << "]";
  }
  if (!rhs.empty()) {
    oss << " rhs=[";
    for (size_t i = 0; i < rhs.size(); ++i) {
      if (i) {
        oss << ", ";
      }
      oss << rhs[i];
    }
    oss << "]";
  }
  return oss.str();
}

std::string formatBoolValue(bool value) {
  return value ? "1" : "0";
}

SignalKey getTerminalPathKey(const naja::DNL::DNLTerminalFull& terminal) {
  SignalKey key;
  const auto pathNames = terminal.getDNLInstance().getPath().getPathNames();
  key.first.reserve(pathNames.size() + 1);
  for (const auto& name : pathNames) {
    key.first.push_back(name.getID());  // LCOV_EXCL_LINE
  }
  key.first.push_back(terminal.getSnlBitTerm()->getName().getID());
  key.second.push_back(
      static_cast<naja::NL::NLID::DesignObjectID>(terminal.getSnlBitTerm()->getBit()));
  return key;
}

std::string getTerminalDisplayName(const naja::DNL::DNLTerminalFull& terminal) {
  std::ostringstream oss;
  const auto pathNames = terminal.getDNLInstance().getPath().getPathNames();
  for (const auto& name : pathNames) {
    oss << name.getString() << ".";
  }
  oss << terminal.getSnlBitTerm()->getName().getString() << "["
      << terminal.getSnlBitTerm()->getBit() << "]";
  return oss.str();
}

std::string formatStringList(const std::vector<std::string>& values, size_t limit) {
  if (values.empty()) {
    return "<none>";
  }

  std::ostringstream oss;
  const size_t printed = std::min(values.size(), limit);
  for (size_t i = 0; i < printed; ++i) {
    if (i) {
      oss << ", ";
    }
    oss << values[i];
  }
  // LCOV_EXCL_START
  if (values.size() > printed) {
  // LCOV_EXCL_STOP
    oss << ", ... +" << (values.size() - printed) << " more";  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  return oss.str();
}

std::vector<std::string> setDifference(const std::set<std::string>& lhs,
                                       const std::set<std::string>& rhs) {
  std::vector<std::string> diff;
  std::set_difference(
      lhs.begin(), lhs.end(), rhs.begin(), rhs.end(), std::back_inserter(diff));
  return diff;
}

std::string describeConnectivitySkipOrigin(ConnectivitySkipOrigin origin) {
  switch (origin) {
    // LCOV_EXCL_START
    case ConnectivitySkipOrigin::NoDriver:
    // LCOV_EXCL_STOP
      return "no-driver";
    case ConnectivitySkipOrigin::MultiDriver:
      return "multi-driver";
    case ConnectivitySkipOrigin::LogicalLoop:
      return "logical-loop";
    case ConnectivitySkipOrigin::MultiClockDomain:
      return "multi-clock-domain";
    case ConnectivitySkipOrigin::OpaqueInternal:
      return "opaque-internal";
    case ConnectivitySkipOrigin::UnknownConstant:
      return "unknown-constant";
    case ConnectivitySkipOrigin::ClockEdge:
      return "clock-edge";
  }
  return "connectivity";  // LCOV_EXCL_LINE
}

std::string describeConnectivitySkipInfo(const ConnectivitySkipInfo& info) {
  if (info.origin == ConnectivitySkipOrigin::OpaqueInternal ||
      info.origin == ConnectivitySkipOrigin::UnknownConstant) {
    return describeConnectivitySkipOrigin(info.origin) + ": " + info.detail;
  }
  std::ostringstream oss;
  oss << describeConnectivitySkipOrigin(info.origin) << " connectivity: "
      << info.detail;
  return oss.str();
}

std::string describeSecSignalKey(const SequentialDesignModel& model,
                                 const SignalKey& key) {
  if (const auto it = model.displayNameByKey.find(key);
      it != model.displayNameByKey.end()) {
    return it->second;
  }
  return signalKeyToString(key);  // LCOV_EXCL_LINE
}

void appendUniqueRole(std::vector<std::string>& roles, const char* role) {
  if (std::find(roles.begin(), roles.end(), role) == roles.end()) {
    roles.push_back(role);
  }
}

struct OutputCoverageSelection {
  AlignedSignals checkedOutputs;
  std::vector<std::string> skippedOutputs;
  std::vector<std::string> multiClockDomainSkippedOutputs;
  std::vector<std::string> opaqueCellSkippedOutputs;
  size_t totalOutputs = 0;
  SequentialEquivalenceResetReport resetReport;
};

struct AlignedSecInterface {
  AlignedSignals inputs;
  AlignedSignals outputs;
  OutputCoverageSelection outputCoverage;
};

struct SharedSecSymbolSpace {
  KInductionProblem problem;
  std::unordered_map<SignalKey, size_t, SignalKeyHash> inputSymbols0;
  std::unordered_map<SignalKey, size_t, SignalKeyHash> inputSymbols1;
  std::unordered_map<SignalKey, size_t, SignalKeyHash> state0Symbols;
  std::unordered_map<SignalKey, size_t, SignalKeyHash> state1Symbols;
  std::unordered_map<size_t, size_t> localToCombined0;
  std::unordered_map<size_t, size_t> localToCombined1;
};

struct RemappedSecExpressions {
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> next0;
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> next1;
};

struct DualRailStateSymbolMaps {
  std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash> state0ByKey;
  std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash> state1ByKey;
  // LCOV_EXCL_START
  std::unordered_map<size_t, DualRailSymbolPair> localState0BySymbol;
  // LCOV_EXCL_STOP
  std::unordered_map<size_t, DualRailSymbolPair> localState1BySymbol;
};

bool isBusBitName(const std::string& name, const std::string& base) {
  return name.size() > base.size() + 2 &&
         name.compare(0, base.size(), base) == 0 &&
         name[base.size()] == '[' &&
         name.back() == ']';
}

std::optional<std::string> resolveResetPort(
    const std::string& port,
    const AlignedSignals& alignedInputs,
    size_t& position) {
  std::vector<size_t> exactMatches;
  std::vector<size_t> bitMatches;
  for (size_t i = 0; i < alignedInputs.names.size(); ++i) {
    const std::string& inputName = alignedInputs.names[i];
    if (inputName == port) {
      exactMatches.push_back(i);
    } else if (port.find('[') == std::string::npos &&
               isBusBitName(inputName, port)) {
      bitMatches.push_back(i);
    }
  }

  if (exactMatches.size() == 1) {
    position = exactMatches.front();
    return std::nullopt;
  }
  if (exactMatches.size() > 1) {
    // LCOV_EXCL_START
    return "Reset bootstrap port `" + port +
           "` matched multiple aligned top-level inputs";
    // LCOV_EXCL_STOP
  }
  if (bitMatches.size() == 1 &&
      alignedInputs.names[bitMatches.front()] == port + "[0]") {
    position = bitMatches.front();
    return std::nullopt;
  }
  if (!bitMatches.empty()) {
    return "Reset bootstrap port `" + port +
           "` matched multiple input bits; name each reset bit explicitly";
  }
  return "Reset bootstrap port `" + port +
         "` was not found among aligned top-level inputs";
}

// The ports of a declared reset as positions in the inputs, with their active
// values, and its clocks. Returns what is wrong with them, if anything.
std::optional<std::string> resolveResetInputs(
    const SecResetSpec& resetSpec,
    const AlignedSignals& alignedInputs,
    std::vector<std::pair<size_t, bool>>& resetInputs,
    std::vector<size_t>& resetClocks) {
  if (!resetSpec.enabled()) {
    return std::nullopt;
  }
  std::unordered_set<size_t> resolved;
  for (const auto& port : resetSpec.ports) {
    size_t position = 0;
    if (auto error = resolveResetPort(port.name, alignedInputs, position)) {
      return error;
    }
    if (!resolved.insert(position).second) {
      return "Reset bootstrap input `" + port.name +
             "` resolves to the same top-level input as another reset port";
    }
    resetInputs.emplace_back(position, port.activeValue);
  }
  for (const auto& clock : resetSpec.clocks) {
    size_t position = 0;
    if (auto error = resolveResetPort(clock, alignedInputs, position)) {
      return error;
    }
    if (!resolved.insert(position).second) {
      return "Reset bootstrap clock `" + clock +
             "` resolves to the same top-level input as another port of the reset";
    }
    resetClocks.push_back(position);
  }
  return std::nullopt;
}

// LCOV_EXCL_START
class SecDualRailVariableMapper final : public DualRailVariableMapper {
 public:
  SecDualRailVariableMapper(
      const std::unordered_map<size_t, DualRailSymbolPair>& stateRails,
      // LCOV_EXCL_STOP
      const std::unordered_map<size_t, size_t>& binarySymbolMap)
      : stateRails_(stateRails), binarySymbolMap_(binarySymbolMap) {}


// LCOV_EXCL_STOP
  ~SecDualRailVariableMapper() override = default;  // LCOV_EXCL_LINE

  DualRailBoolExpr mapVariable(size_t symbol) override {
    if (const auto stateIt = stateRails_.find(symbol);
        stateIt != stateRails_.end()) {
      return DualRailBoolExpr{
          BoolExpr::Var(stateIt->second.mayBeOne),
          BoolExpr::Var(stateIt->second.mayBeZero)};
    }

    if (symbol < 2) {
      return symbol == 1  // LCOV_EXCL_LINE
                 ? DualRailBoolExpr{  // LCOV_EXCL_LINE
                       BoolExpr::createTrue(), BoolExpr::createFalse()}  // LCOV_EXCL_LINE
                 : DualRailBoolExpr{  // LCOV_EXCL_LINE
                       BoolExpr::createFalse(), BoolExpr::createTrue()};  // LCOV_EXCL_LINE
    }

    if (const auto mappedIt = binarySymbolMap_.find(symbol);
        mappedIt != binarySymbolMap_.end()) {
      return DualRailBoolExpr{
          BoolExpr::Var(mappedIt->second),
          BoolExpr::Not(BoolExpr::Var(mappedIt->second))};
    }
    // Extraction rejects unpublished support before dual-rail conversion.
    // LCOV_EXCL_START
    throw std::runtime_error(
        "SEC formula contains unpublished internal support v" +
        std::to_string(symbol));
    // LCOV_EXCL_STOP
  }

 private:
  const std::unordered_map<size_t, DualRailSymbolPair>& stateRails_;
  const std::unordered_map<size_t, size_t>& binarySymbolMap_;
};

struct ScopedDnlContext {
  explicit ScopedDnlContext(naja::NL::SNLDesign* top)
      : universe_(naja::NL::NLUniverse::get()),
        previousTop_(universe_ ? universe_->getTopDesign() : nullptr) {
    if (universe_ == nullptr) {
      throw std::runtime_error("NLUniverse not created for SEC cone tracing");  // LCOV_EXCL_LINE
    }

    KEPLER_FORMAL::destroyDnl();
    universe_->setTopDesign(top);
    dnl_ = naja::DNL::get();
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP

  ~ScopedDnlContext() {
    KEPLER_FORMAL::destroyDnl();
    if (universe_ != nullptr && previousTop_ != nullptr) {
      universe_->setTopDesign(previousTop_);
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP
  }

  naja::DNL::DNLFull* dnl() const {
    return dnl_;
  }

 private:
  // LCOV_EXCL_START
  naja::NL::NLUniverse* universe_ = nullptr;
  // LCOV_EXCL_STOP
  naja::NL::SNLDesign* previousTop_ = nullptr;
  naja::DNL::DNLFull* dnl_ = nullptr;
};

std::optional<naja::DNL::DNLID> findTermByDisplayName(
    // LCOV_EXCL_START
    naja::DNL::DNLFull* dnl,
    // LCOV_EXCL_STOP
    const std::string& signalName) {
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (getTerminalDisplayName(term) == signalName) {
      return termID;
    }
  }
  return std::nullopt;  // LCOV_EXCL_LINE
}

std::optional<naja::DNL::DNLID> findTermByKey(naja::DNL::DNLFull* dnl,
                                              const SignalKey& key) {
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      // LCOV_EXCL_START
      continue;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (getTerminalPathKey(term) == key) {
      // LCOV_EXCL_START
      return termID;
      // LCOV_EXCL_STOP
    }
  }
  return std::nullopt;  // LCOV_EXCL_LINE
}

// LCOV_EXCL_START


// LCOV_EXCL_STOP
std::vector<naja::DNL::DNLID> resolveTermsByKey(
    naja::DNL::DNLFull* dnl,
    // LCOV_EXCL_START
    const std::vector<SignalKey>& keys) {
    // LCOV_EXCL_STOP
  std::vector<naja::DNL::DNLID> resolved;
  resolved.reserve(keys.size());
  for (const auto& key : keys) {
    if (auto termID = findTermByKey(dnl, key); termID.has_value()) {
      resolved.push_back(*termID);
    }
  }
  return resolved;
}

std::string formatConeTerm(naja::DNL::DNLFull* dnl, naja::DNL::DNLID termID) {
  const auto& term = dnl->getDNLTerminalFromID(termID);
  if (term.isNull()) {
    return "<null>";  // LCOV_EXCL_LINE
  }
  if (term.getIsoID() == naja::DNL::DNLID_MAX) {
    return getTerminalDisplayName(term);  // LCOV_EXCL_LINE
  }

  const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID());
  if (iso.isConstant0()) {
    return "Constant 0";  // LCOV_EXCL_LINE
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP
  if (iso.isConstant1()) {
    return "Constant 1";  // LCOV_EXCL_LINE
  }
  return getTerminalDisplayName(term);
}

struct ConeTrace {
  std::vector<std::vector<std::string>> levels;
  std::set<std::string> allTerms;
};

ConeTrace buildConeTrace(naja::DNL::DNLFull* dnl,
                         naja::DNL::DNLID seedTermID,
                         const std::vector<naja::DNL::DNLID>& environmentInputs) {
  ConeTrace trace;
  // LCOV_EXCL_START
  std::vector<bool> isEnvironmentInput(dnl->getDNLTerms().size(), false);
  for (const auto termID : environmentInputs) {
  // LCOV_EXCL_STOP
    if (termID < isEnvironmentInput.size()) {
      isEnvironmentInput[termID] = true;
    // LCOV_EXCL_START
    }
  }
  // LCOV_EXCL_STOP

  const auto seedIsoID = dnl->getDNLTerminalFromID(seedTermID).getIsoID();
  if (seedIsoID == naja::DNL::DNLID_MAX) {
    return trace;  // LCOV_EXCL_LINE
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP

  std::vector<naja::DNL::DNLID> currentIsos = {seedIsoID};
  std::unordered_set<naja::DNL::DNLID> visitedIsos;
  while (!currentIsos.empty()) {
    // LCOV_EXCL_START
    std::set<std::string> levelTerms;
    // LCOV_EXCL_STOP
    std::vector<naja::DNL::DNLID> nextIsos;

    for (const auto isoID : currentIsos) {
      if (isoID == naja::DNL::DNLID_MAX || !visitedIsos.insert(isoID).second) {
        continue;
      }

      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      if (iso.isConstant0()) {
        levelTerms.insert("Constant 0");  // LCOV_EXCL_LINE
        continue;  // LCOV_EXCL_LINE
      }
      if (iso.isConstant1()) {
        // LCOV_EXCL_START
        levelTerms.insert("Constant 1");  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
        continue;  // LCOV_EXCL_LINE
      }

      for (const auto driver : iso.getDrivers()) {
        if (driver == naja::DNL::DNLID_MAX) {
          continue;  // LCOV_EXCL_LINE
        }

        const auto& driverTerm = dnl->getDNLTerminalFromID(driver);
        if (driverTerm.isNull()) {
          continue;  // LCOV_EXCL_LINE
        }

        levelTerms.insert(formatConeTerm(dnl, driver));
        if (driver < isEnvironmentInput.size() && isEnvironmentInput[driver]) {
          continue;
        }

        const auto& inst = driverTerm.getDNLInstance();
        for (naja::DNL::DNLID termID = inst.getTermIndexes().first;
             termID != naja::DNL::DNLID_MAX && termID <= inst.getTermIndexes().second;
             ++termID) {
          const auto& term = dnl->getDNLTerminalFromID(termID);
          if (term.isNull()) {
            continue;  // LCOV_EXCL_LINE
          }
          if (term.getSnlBitTerm()->getDirection() ==
              naja::NL::SNLBitTerm::Direction::Output) {
            continue;
          }
          if (term.getIsoID() != naja::DNL::DNLID_MAX) {
            // LCOV_EXCL_START
            nextIsos.push_back(term.getIsoID());
            // LCOV_EXCL_STOP
          }
        }
      }
    }

    if (!levelTerms.empty()) {
      std::vector<std::string> orderedTerms(levelTerms.begin(), levelTerms.end());
      trace.allTerms.insert(orderedTerms.begin(), orderedTerms.end());
      trace.levels.push_back(std::move(orderedTerms));
    // LCOV_EXCL_START
    }

    std::sort(nextIsos.begin(), nextIsos.end());
    // LCOV_EXCL_STOP
    nextIsos.erase(std::unique(nextIsos.begin(), nextIsos.end()), nextIsos.end());
    currentIsos = std::move(nextIsos);
  }

  return trace;
}

std::string formatConeLevels(const ConeTrace& trace) {
  constexpr size_t kMaxLevels = 12;
  constexpr size_t kMaxTermsPerLevel = 12;

  if (trace.levels.empty()) {
    return "    <no traced cone terms>\n";  // LCOV_EXCL_LINE
  }

  std::ostringstream oss;
  const size_t printedLevels = std::min(trace.levels.size(), kMaxLevels);
  // LCOV_EXCL_START
  for (size_t level = 0; level < printedLevels; ++level) {
  // LCOV_EXCL_STOP
    oss << "    step " << level << ": "
        // LCOV_EXCL_START
        << formatStringList(trace.levels[level], kMaxTermsPerLevel) << "\n";
        // LCOV_EXCL_STOP
  }
  if (trace.levels.size() > printedLevels) {
    oss << "    ... +" << (trace.levels.size() - printedLevels)  // LCOV_EXCL_LINE
        << " more trace steps\n";  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  return oss.str();
}

struct ConeDiffReport {
  ConeTrace trace;
  std::string error;
};

// LCOV_EXCL_START
ConeDiffReport buildConeDiffReport(naja::NL::SNLDesign* top,
// LCOV_EXCL_STOP
                                   const std::string& differenceSignal,
                                   const std::vector<SignalKey>& environmentInputs) {
  ConeDiffReport report;
  ScopedDnlContext dnlContext(top);
  auto* dnl = dnlContext.dnl();

  const auto seedTermID = findTermByDisplayName(dnl, differenceSignal);
  if (!seedTermID.has_value()) {
    report.error =  // LCOV_EXCL_LINE
        "could not resolve the differing SEC signal back into the DNL";
    return report;  // LCOV_EXCL_LINE
  }

  report.trace = buildConeTrace(
      dnl, *seedTermID, resolveTermsByKey(dnl, environmentInputs));
  return report;
}

std::string formatConeTraceback(const KInductionResult::CounterexampleWitness& witness,
                                const SequentialDesignModel& model0,
                                // LCOV_EXCL_START
                                const SequentialDesignModel& model1,
                                naja::NL::SNLDesign* top0,
                                naja::NL::SNLDesign* top1) {
  if (witness.outputMismatches.empty()) {
    return "";  // LCOV_EXCL_LINE
  }
  const auto& differencePoint = witness.outputMismatches.front();

  std::ostringstream oss;
  oss << "Traceback for first differing point `" << differencePoint.signal
      << "` at " << (model0.clockLevelInputs.empty() ? "cycle " : "step ")
      << witness.badFrame << ":\n";


// LCOV_EXCL_STOP
  if (top0 == nullptr || top1 == nullptr) {
    oss << "  Cone traceback unavailable: compact SEC released the "
           "elaborated designs after model extraction.\n";
    return oss.str();
  }

  const auto report0 = buildConeDiffReport(
      top0, differencePoint.signal, model0.environmentInputs);
  const auto report1 = buildConeDiffReport(
      top1, differencePoint.signal, model1.environmentInputs);

  if (!report0.error.empty() || !report1.error.empty()) {
    oss << "  Cone traceback unavailable: ";  // LCOV_EXCL_LINE
    if (!report0.error.empty()) {  // LCOV_EXCL_LINE
      oss << "design0 " << report0.error;  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    if (!report0.error.empty() && !report1.error.empty()) {  // LCOV_EXCL_LINE
      oss << "; ";  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }  // LCOV_EXCL_LINE
    if (!report1.error.empty()) {  // LCOV_EXCL_LINE
      oss << "design1 " << report1.error;  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    oss << "\n";  // LCOV_EXCL_LINE
    return oss.str();  // LCOV_EXCL_LINE
  }

  oss << "  design0 cone to environment inputs:\n"
      << formatConeLevels(report0.trace);
  // LCOV_EXCL_START
  oss << "  design1 cone to environment inputs:\n"
  // LCOV_EXCL_STOP
      << formatConeLevels(report1.trace);

  constexpr size_t kMaxDiffTerms = 20;
  const auto onlyInDesign0 =
      setDifference(report0.trace.allTerms, report1.trace.allTerms);
  const auto onlyInDesign1 =
      setDifference(report1.trace.allTerms, report0.trace.allTerms);
  oss << "  cone terms only in design0: "
      // LCOV_EXCL_START
      << formatStringList(onlyInDesign0, kMaxDiffTerms) << "\n";
  oss << "  cone terms only in design1: "
  // LCOV_EXCL_STOP
      << formatStringList(onlyInDesign1, kMaxDiffTerms) << "\n";

  return oss.str();
}

std::string formatCounterexampleWitness(const KInductionResult& result,
                                        const SequentialDesignModel& model0,
                                        const SequentialDesignModel& model1,
                                        naja::NL::SNLDesign* top0,
                                        naja::NL::SNLDesign* top1) {
  if (!result.witness.has_value()) {
    return "";  // LCOV_EXCL_LINE
  }

  const auto& witness = *result.witness;
  // With clock levels a step is no clock cycle.
  const std::string unit = model0.clockLevelInputs.empty() ? "cycle " : "step ";
  std::ostringstream oss;
  if (!witness.resetInputTrace.empty()) {
    oss << "The trace starts after " << witness.resetInputTrace.size()
        << " steps that give every register behind the output a known value.\n";
  }
  oss << "Counterexample reaches the first bad frame at " << unit
      << witness.badFrame << ".\n";

  if (witness.inputTrace.empty()) {
    oss << "Input trace: <none>\n";  // LCOV_EXCL_LINE
  } else {  // LCOV_EXCL_LINE
    oss << "Input trace:\n";
    for (const auto& frame : witness.inputTrace) {
      oss << "  " << unit << frame.frame << ": ";
      if (frame.assignments.empty()) {
        oss << "<no environment inputs>";  // LCOV_EXCL_LINE
      } else {  // LCOV_EXCL_LINE
        for (size_t i = 0; i < frame.assignments.size(); ++i) {
          if (i) {
            oss << ", ";
          }
          oss << frame.assignments[i].signal << "="
              << formatBoolValue(frame.assignments[i].value);
        }
      }
      oss << "\n";
    // LCOV_EXCL_START
    }
  }
  // LCOV_EXCL_STOP

  if (!witness.outputMismatches.empty()) {
    oss << "Observed output mismatches at " << unit << witness.badFrame << ":\n";
    // LCOV_EXCL_START
    for (const auto& mismatch : witness.outputMismatches) {
      oss << "  " << mismatch.signal << ": design0="
      // LCOV_EXCL_STOP
          << formatBoolValue(mismatch.design0Value)
          << ", design1=" << formatBoolValue(mismatch.design1Value) << "\n";
    }
  }

  oss << formatConeTraceback(witness, model0, model1, top0, top1);

  return oss.str();
}

std::map<SignalKey, std::string, SignalKeyLess> buildKeyToNameMap(
    const std::vector<SignalKey>& keys,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames,
    const char* label) {
  std::map<SignalKey, std::string, SignalKeyLess> byKey;
  for (const auto& key : keys) {
    const auto nameIt = displayNames.find(key);
    if (nameIt == displayNames.end()) {
      throw std::runtime_error(  // LCOV_EXCL_LINE
          std::string("Missing display name for SEC ") + label);  // LCOV_EXCL_LINE
    }
    const auto [_, inserted] = byKey.emplace(key, nameIt->second);
    if (!inserted) {
      throw std::runtime_error(  // LCOV_EXCL_LINE
          std::string("Duplicate SEC ") + label + " key `" + signalKeyToString(key) + "`");  // LCOV_EXCL_LINE
    }
  }
  return byKey;
}

std::vector<std::string> sortedNames(
    const std::map<SignalKey, std::string, SignalKeyLess>& byKey) {
  std::vector<std::string> names;
  names.reserve(byKey.size());
  for (const auto& [_, name] : byKey) {
    names.push_back(name);
  }
  return names;
}

AlignedSignals alignSignalsByName(
    const std::vector<SignalKey>& keys0,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames0,
    const std::vector<SignalKey>& keys1,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames1,
    const char* label) {
  // Inputs/outputs are part of the user-visible contract, so SEC requires an
  // exact stable-key match before any proof engine is allowed to run.
  const auto byKey0 = buildKeyToNameMap(keys0, displayNames0, label);
  const auto byKey1 = buildKeyToNameMap(keys1, displayNames1, label);
  if (byKey0.size() != byKey1.size()) {
    throw std::runtime_error(
        describeMismatchedNames(sortedNames(byKey0), sortedNames(byKey1), label));
  }

  auto it0 = byKey0.begin();
  auto it1 = byKey1.begin();
  for (; it0 != byKey0.end() && it1 != byKey1.end(); ++it0, ++it1) {
    if (it0->first != it1->first) {
      throw std::runtime_error(
          describeMismatchedNames(sortedNames(byKey0), sortedNames(byKey1), label));
    }
  }

  AlignedSignals aligned;
  aligned.names.reserve(byKey0.size());
  aligned.keys0.reserve(byKey0.size());
  aligned.keys1.reserve(byKey0.size());
  for (const auto& [key, displayName] : byKey0) {
    aligned.names.push_back(displayName);
    aligned.keys0.push_back(key);
    aligned.keys1.push_back(key);
  }
  return aligned;
}

OutputCoverageSelection selectCoveredObservedOutputs(
    const AlignedSignals& allObservedOutputs,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1) {
  // Extraction records both connectivity failures and opaque internal
  // frontiers as per-output skips before interface alignment.
  OutputCoverageSelection selection;
  selection.totalOutputs = allObservedOutputs.names.size();
  selection.checkedOutputs.names.reserve(allObservedOutputs.names.size());
  selection.checkedOutputs.keys0.reserve(allObservedOutputs.names.size());
  selection.checkedOutputs.keys1.reserve(allObservedOutputs.names.size());

  for (size_t i = 0; i < allObservedOutputs.names.size(); ++i) {
    const auto& key0 = allObservedOutputs.keys0[i];
    const auto& key1 = allObservedOutputs.keys1[i];
    const auto& name = allObservedOutputs.names[i];

    const auto skip0 = model0.connectivitySkipInfoByKey.find(key0);
    const auto skip1 = model1.connectivitySkipInfoByKey.find(key1);
    if (skip0 != model0.connectivitySkipInfoByKey.end() ||
        skip1 != model1.connectivitySkipInfoByKey.end()) {
      std::vector<std::string> reasons;
      if (skip0 != model0.connectivitySkipInfoByKey.end()) {
        reasons.push_back(
            "design0 " + describeConnectivitySkipInfo(skip0->second));
      }
      if (skip1 != model1.connectivitySkipInfoByKey.end()) {
        reasons.push_back(
            "design1 " + describeConnectivitySkipInfo(skip1->second));
      }
      const std::string skippedOutput = name + ": " + joinReasons(reasons);
      selection.skippedOutputs.push_back(skippedOutput);
      const bool skippedByMultiClockDomain =
          (skip0 != model0.connectivitySkipInfoByKey.end() &&
           skip0->second.origin == ConnectivitySkipOrigin::MultiClockDomain) ||
          (skip1 != model1.connectivitySkipInfoByKey.end() &&
           skip1->second.origin == ConnectivitySkipOrigin::MultiClockDomain);
      if (skippedByMultiClockDomain) {
        selection.multiClockDomainSkippedOutputs.push_back(skippedOutput);
      }
      const bool skippedByOpaqueCell =
          (skip0 != model0.connectivitySkipInfoByKey.end() &&
           skip0->second.origin == ConnectivitySkipOrigin::OpaqueInternal) ||
          (skip1 != model1.connectivitySkipInfoByKey.end() &&
           skip1->second.origin == ConnectivitySkipOrigin::OpaqueInternal);
      if (skippedByOpaqueCell) {
        selection.opaqueCellSkippedOutputs.push_back(skippedOutput);
      }
      continue;
    }

    if (model0.observedOutputExprByKey.find(key0) ==
            model0.observedOutputExprByKey.end() ||
        model1.observedOutputExprByKey.find(key1) ==
            model1.observedOutputExprByKey.end()) {
      throw std::runtime_error(
          "Missing observed output expression for aligned SEC output `" +
          name + "`");
    }

    selection.checkedOutputs.names.push_back(name);
    selection.checkedOutputs.keys0.push_back(key0);
    selection.checkedOutputs.keys1.push_back(key1);
  }

  return selection;
}

SequentialEquivalenceResult makeSecResult(
    SequentialEquivalenceStatus status,
    size_t bound,
    // LCOV_EXCL_START
    std::string reason,
    // LCOV_EXCL_STOP
    const OutputCoverageSelection& coverage,
    std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports = {},
    std::optional<KInductionResult::CounterexampleWitness> witness =
        std::nullopt) {
  SequentialEquivalenceResult result;
  result.status = status;
  result.bound = bound;
  result.reason = std::move(reason);
  // LCOV_EXCL_START
  result.coveredOutputs = coverage.checkedOutputs.names.size();
  // LCOV_EXCL_STOP
  result.totalOutputs = coverage.totalOutputs;
  if (result.status == SequentialEquivalenceStatus::Equivalent &&
      result.coveredOutputs > 0 &&
      result.coveredOutputs < result.totalOutputs) {
    result.status = SequentialEquivalenceStatus::PartiallyProved;
  }
  result.skippedObservedOutputs = coverage.skippedOutputs;
  result.multiClockDomainSkippedOutputs =
      coverage.multiClockDomainSkippedOutputs;
  result.opaqueCellSkippedOutputs = coverage.opaqueCellSkippedOutputs;
  result.extractedBoundaryReports = std::move(extractedBoundaryReports);
  result.resetReport = coverage.resetReport;
  result.witness = std::move(witness);
  return result;
}

std::string outputNameForProblemIndex(const KInductionProblem& problem,
                                      size_t outputIndex) {
  return outputIndex < problem.observedOutputNames.size()
             ? problem.observedOutputNames[outputIndex]
             : std::to_string(outputIndex);  // LCOV_EXCL_LINE
}

std::vector<bool> makeInitialPdrCoveredOutputs(
    const KInductionProblem& problem) {
  // No SEC strategy stage is allowed to pre-cover an output.  PDR coverage
  // starts empty and is filled only after PDR proves the selected batch.
  return std::vector<bool>(problem.observedOutputExprs0.size(), false);
}

void markPdrOutputRangeCovered(
    // LCOV_EXCL_START
    std::vector<bool>& coveredOutputs,
    std::unordered_map<size_t, std::string>& skipReasons,
    size_t firstOutput,
    // LCOV_EXCL_STOP
    size_t endOutput) {
  const size_t cappedEnd = std::min(endOutput, coveredOutputs.size());
  for (size_t outputIndex = firstOutput; outputIndex < cappedEnd;
       ++outputIndex) {
    coveredOutputs[outputIndex] = true;
    skipReasons.erase(outputIndex);
  }
// LCOV_EXCL_START
}
// LCOV_EXCL_STOP

void markPdrOutputRangeSkipped(
    std::vector<bool>& coveredOutputs,
    std::unordered_map<size_t, std::string>& skipReasons,
    size_t firstOutput,
    size_t endOutput,
    const std::string& reason) {
  const size_t cappedEnd = std::min(endOutput, coveredOutputs.size());
  for (size_t outputIndex = firstOutput; outputIndex < cappedEnd;
       ++outputIndex) {
    coveredOutputs[outputIndex] = false;
    skipReasons[outputIndex] = reason;
  }
}

OutputCoverageSelection buildCoverageWithDualRailOutputSkips(
    const OutputCoverageSelection& baseCoverage,
    const KInductionProblem& problem,
    const std::vector<bool>& coveredOutputs,
    const std::unordered_map<size_t, std::string>& skipReasons) {
  if (coveredOutputs.empty()) {
    return baseCoverage;  // LCOV_EXCL_LINE
  }
  // LCOV_DISABLED_START
  if (baseCoverage.checkedOutputs.names.size() != coveredOutputs.size()) {
  // LCOV_DISABLED_STOP
    return baseCoverage;  // LCOV_EXCL_LINE
  }
  if (static_cast<size_t>(
          std::count(coveredOutputs.begin(), coveredOutputs.end(), true)) ==
          coveredOutputs.size() &&
      skipReasons.empty()) {
    return baseCoverage;
  }

  OutputCoverageSelection coverage = baseCoverage;
  coverage.checkedOutputs.names.clear();
  coverage.checkedOutputs.keys0.clear();
  // LCOV_DISABLED_START
  coverage.checkedOutputs.keys1.clear();
  // LCOV_DISABLED_STOP
  for (size_t i = 0; i < coveredOutputs.size(); ++i) {
    if (coveredOutputs[i]) {
      coverage.checkedOutputs.names.push_back(baseCoverage.checkedOutputs.names[i]);
      coverage.checkedOutputs.keys0.push_back(baseCoverage.checkedOutputs.keys0[i]);
      coverage.checkedOutputs.keys1.push_back(baseCoverage.checkedOutputs.keys1[i]);
      continue;
    }

    const auto reasonIt = skipReasons.find(i);
    std::string reason;
    if (reasonIt != skipReasons.end()) {
      reason = reasonIt->second;
    } else if (problem.dualRailOutputSkipReasons.size() ==
                   coveredOutputs.size() &&  // LCOV_EXCL_LINE
               !problem.dualRailOutputSkipReasons[i].empty()) {  // LCOV_EXCL_LINE
      reason = problem.dualRailOutputSkipReasons[i];  // LCOV_EXCL_LINE
    } else {  // LCOV_EXCL_LINE
      reason = "dual-rail proof was inconclusive";  // LCOV_EXCL_LINE
    }
    coverage.skippedOutputs.push_back(
        outputNameForProblemIndex(problem, i) + ": " + reason);
  }
  return coverage;
}

std::vector<size_t> collectOutputsRequiringDualRailEngineProof(
    const KInductionProblem& problem) {
  std::vector<size_t> outputIndices;
  outputIndices.reserve(problem.observedOutputExprs0.size());
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    if (problem.dualRailOutputSkipReasons.size() ==
            problem.observedOutputExprs0.size() &&
        !problem.dualRailOutputSkipReasons[i].empty()) {
      continue; // LCOV_EXCL_LINE
    }
    outputIndices.push_back(i);
  // LCOV_DISABLED_START
  }
  return outputIndices;
  // LCOV_DISABLED_STOP
}

void rebuildSelectedOutputProperty(KInductionProblem& problem) {
  BoolExpr* property = BoolExpr::createTrue();
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    property = BoolExpr::And(
        property,
        makeEqualityExpr(problem.observedOutputExprs0[i],
                         problem.observedOutputExprs1[i]));
  }
  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  problem.inductionProperty = nullptr;
  problem.inductionBad = nullptr;
}

KInductionProblem makeOutputSubsetProblem(
    const KInductionProblem& source,
    const std::vector<size_t>& outputIndices) {
  // LCOV_DISABLED_START
  KInductionProblem subset = source;
  // LCOV_DISABLED_STOP
  subset.observedOutputs.clear();
  subset.observedOutputNames.clear();
  subset.observedOutputExprs0.clear();
  subset.observedOutputExprs1.clear();
  subset.dualRailObservedOutputs0.clear();
  subset.dualRailObservedOutputs1.clear();
  subset.dualRailOutputStrictEqualityExprs.clear();
  subset.dualRailOutputSkipReasons.clear();

  // LCOV_DISABLED_START
  const bool copyObservedKeys =
  // LCOV_DISABLED_STOP
      source.observedOutputs.size() == source.observedOutputExprs0.size();
  const bool copySkipReasons =
      source.dualRailOutputSkipReasons.size() ==
      source.observedOutputExprs0.size();
  const bool copyStrictEqualityExprs =
      source.dualRailOutputStrictEqualityExprs.size() ==
      source.observedOutputExprs0.size();
  for (const size_t outputIndex : outputIndices) {
    if (copyObservedKeys) {
      subset.observedOutputs.push_back(source.observedOutputs[outputIndex]);  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    subset.observedOutputNames.push_back(
        outputNameForProblemIndex(source, outputIndex));
    subset.observedOutputExprs0.push_back(
        source.observedOutputExprs0[outputIndex]);
    subset.observedOutputExprs1.push_back(
        source.observedOutputExprs1[outputIndex]);
    if (source.dualRailObservedOutputs0.size() ==
            source.observedOutputExprs0.size() &&
        source.dualRailObservedOutputs1.size() ==
            source.observedOutputExprs0.size()) {
      subset.dualRailObservedOutputs0.push_back(
          source.dualRailObservedOutputs0[outputIndex]);
      subset.dualRailObservedOutputs1.push_back(
          source.dualRailObservedOutputs1[outputIndex]);
    }
    if (copyStrictEqualityExprs) {
      subset.dualRailOutputStrictEqualityExprs.push_back(
          source.dualRailOutputStrictEqualityExprs[outputIndex]);
    }
    if (copySkipReasons) {
      subset.dualRailOutputSkipReasons.push_back(
          source.dualRailOutputSkipReasons[outputIndex]);
    }
  }
  rebuildSelectedOutputProperty(subset);
  subset.description = source.description + " selected output repair";
  // LCOV_DISABLED_START
  return subset;
}

OutputCoverageSelection buildCoverageSkippingOutputIndices( // LCOV_EXCL_LINE
    const OutputCoverageSelection& baseCoverage,
    const KInductionProblem& problem,
    // LCOV_DISABLED_STOP
    const std::vector<size_t>& skippedOutputIndices,
    const std::string& reason) {
  std::vector<bool> coveredOutputs(problem.observedOutputExprs0.size(), true); // LCOV_EXCL_LINE
  // LCOV_DISABLED_START
  std::unordered_map<size_t, std::string> skipReasons; // LCOV_EXCL_LINE
  for (const size_t outputIndex : skippedOutputIndices) { // LCOV_EXCL_LINE
    if (outputIndex < coveredOutputs.size()) { // LCOV_EXCL_LINE
    // LCOV_DISABLED_STOP
      coveredOutputs[outputIndex] = false; // LCOV_EXCL_LINE
      skipReasons.emplace(outputIndex, reason); // LCOV_EXCL_LINE
    } // LCOV_EXCL_LINE
  }
  return buildCoverageWithDualRailOutputSkips( // LCOV_EXCL_LINE
      baseCoverage, problem, coveredOutputs, skipReasons); // LCOV_EXCL_LINE
} // LCOV_EXCL_LINE

void logSecDiagLine(bool secDiagEnabled, const char* message);

// What the declared start values, or the declared reset, leave unknown.
SequentialEquivalenceResetReport resetReport(const SequentialDesignModel& model0,
                                             const SequentialDesignModel& model1,
                                             const StartState& start,
                                             size_t resetCycles) {
  constexpr size_t kExamples = 8;
  SequentialEquivalenceResetReport report;
  report.resetCycles = resetCycles;
  for (size_t design = 0; design < 2; ++design) {
    const auto& model = design == 0 ? model0 : model1;
    const auto& unknown = start.unknownState[design];
    auto& state = report.unknownState[design];
    state.unknownBits = unknown.size();
    state.stateBits = model.stateBits.size() - model.clockLevelInputs.size();
    for (size_t i = 0; i < std::min(kExamples, unknown.size()); ++i) {
      state.examples.push_back(describeSecSignalKey(model, unknown[i]));
    }
  }
  return report;
}

template <typename MapT>
void assignSymbols(const std::vector<SignalKey>& keys,
                   MapT& output,
                   std::vector<size_t>& allSymbols,
                   size_t& nextSymbol);

std::unordered_map<size_t, size_t> buildLocalToCombinedMap(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& inputSymbols,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& stateSymbols);

void logSecDiagLine(bool secDiagEnabled, const char* message) {
  if (!secDiagEnabled) {
    return;
  }
  fprintf(stderr, "%s\n", message);
  fflush(stderr);
}

bool pdrStrategyStatsEnabled() {
  return std::getenv("KEPLER_SEC_PDR_STATS") != nullptr;
}

std::vector<std::string> secStrategyCommaListFromEnv(const char* name) {
  const char* valueText = std::getenv(name);
  if (valueText == nullptr || *valueText == '\0') {
    return {};
  }

  std::vector<std::string> values;
  std::string current;
  std::istringstream stream(valueText);
  // LCOV_DISABLED_START
  while (std::getline(stream, current, ',')) {
  // LCOV_DISABLED_STOP
    current.erase(
        current.begin(),
        std::find_if(
            current.begin(), current.end(), [](unsigned char ch) {
              return !std::isspace(ch);
            }));
    current.erase(
        std::find_if(
            current.rbegin(), current.rend(), [](unsigned char ch) {
              return !std::isspace(ch);
            }).base(),
        current.end());
    if (!current.empty()) {
      values.push_back(current);
    }
  }
  return values;
}

size_t secStrategySizeLimitFromEnv(const char* name, size_t defaultValue) {
  const char* valueText = std::getenv(name);
  if (valueText == nullptr || *valueText == '\0') {
    return defaultValue;
  }
  const auto value = std::strtoull(valueText, nullptr, 10);
  return value == 0 ? defaultValue : static_cast<size_t>(value);
}

bool secSummaryStatsEnabled() {
  return std::getenv("KEPLER_SEC_SUMMARY_STATS") != nullptr ||
         pdrStrategyStatsEnabled();
}

constexpr size_t kMaxDualRailResidualOutputs = 128;
constexpr size_t kMaxDualRailResidualProofStateSymbols = 4096;
constexpr size_t kMaxDualRailResidualConcretePrecheckOutputs = 16;

enum class DualRailResidualEngine {
  KInduction,
  Imc,
};

struct DualRailResidualProofState {
  std::vector<bool> coveredOutputs;
  std::unordered_map<size_t, std::string> skipReasons;
  std::optional<SequentialEquivalenceResult> terminalResult;
  size_t provedBound = 0;
};

const char* dualRailResidualEngineName(DualRailResidualEngine engine) {
  switch (engine) {
    case DualRailResidualEngine::KInduction:
      return "k-induction";
    case DualRailResidualEngine::Imc:
      return "IMC";
  }
  return "selected engine";  // LCOV_EXCL_LINE
}

void markDualRailResidualOutputsCovered(
    const std::vector<size_t>& outputIndices,
    DualRailResidualProofState& proofState) {
  for (const size_t outputIndex : outputIndices) {
    if (outputIndex < proofState.coveredOutputs.size()) {
      proofState.coveredOutputs[outputIndex] = true;
      proofState.skipReasons.erase(outputIndex);
    }
  }
}

void markDualRailResidualOutputSkipped(
    size_t outputIndex,
    const KInductionProblem& problem,
    DualRailResidualEngine engine,
    DualRailResidualProofState& proofState,
    const std::string& reason) {
  if (outputIndex >= proofState.coveredOutputs.size()) {
    return;  // LCOV_EXCL_LINE
  }
  proofState.coveredOutputs[outputIndex] = false;
  proofState.skipReasons[outputIndex] = reason.empty()
                                            ? std::string("dual-rail ") +
                                                  dualRailResidualEngineName(engine) +
                                                  " proof was inconclusive for this output"
                                            : reason;  // LCOV_EXCL_LINE
  if (isSecDiagEnabled() || secSummaryStatsEnabled()) {
    emitSecDiag(
        "SEC diag: dual-rail ", dualRailResidualEngineName(engine),
        " leaves residual output uncovered: ",
        outputNameForProblemIndex(problem, outputIndex));
  }
}

void markDualRailResidualOutputsSkipped(
    const std::vector<size_t>& outputIndices,
    const KInductionProblem& problem,
    DualRailResidualEngine engine,
    DualRailResidualProofState& proofState,
    const std::string& reason) {
  for (const size_t outputIndex : outputIndices) {
    markDualRailResidualOutputSkipped(
        outputIndex, problem, engine, proofState, reason);
  }
}

size_t dualRailResidualStateSymbolCount(const KInductionProblem& problem) {
  return problem.usesDualRailStateEncoding
             ? problem.dualRailStatePairs.size() * 2
             : problem.totalStateCount;  // LCOV_EXCL_LINE
}

bool shouldRunDualRailResidualCounterexampleSweep(
    const KInductionProblem& problem) {
  if (!problem.usesDualRailStateEncoding) {
    return true;  // LCOV_EXCL_LINE
  }

  // The residual sweep is a concrete-counterexample shortcut before deferred
  // induction.  Once the rail-state surface crosses the small-proof threshold,
  // the base checker decomposes the sweep across many output cones and can
  // dominate runtime for equivalent designs.  Leave those cases to the selected
  // engine proof and its final base validation instead.
  return dualRailResidualStateSymbolCount(problem) <=
         kMaxDualRailResidualProofStateSymbols;
}

bool shouldSkipLargeDualRailResidualProofSurface(
    const KInductionProblem& problem,
    size_t residualOutputCount,
    DualRailResidualEngine engine) {
  if (!problem.usesDualRailStateEncoding || residualOutputCount == 0) {
    return false;  // LCOV_EXCL_LINE
  }
  if (engine == DualRailResidualEngine::KInduction) {
    // K-induction must get the actual residual obligation.  Large surfaces may
    // still finish inconclusive after strict KI splitting, but they must not be
    // pre-skipped before the selected engine has tried to prove them.
    return false;
  }
  // This guard is for truly oversized residual surfaces.  It reports
  // inconclusive/skipped coverage instead of accepting unproved outputs.
  return residualOutputCount > kMaxDualRailResidualOutputs && // LCOV_EXCL_LINE
         dualRailResidualStateSymbolCount(problem) > // LCOV_EXCL_LINE
             kMaxDualRailResidualProofStateSymbols;
}

std::optional<KInductionResult::CounterexampleWitness>
findDualRailResidualCounterexample(const KInductionProblem& subsetProblem,
                                   KEPLER_FORMAL::Config::SolverType solverType,
                                   // LCOV_DISABLED_START
                                   size_t maxK) {
                                   // LCOV_DISABLED_STOP
  for (size_t depth = 0; depth <= maxK; ++depth) {
    if (auto witness = SEC::findBaseCounterexampleAtFrontier(
            subsetProblem, solverType, depth, maxK);
        witness.has_value()) {
      return witness; // LCOV_EXCL_LINE
    }
  }
  return std::nullopt;
}

bool findAndRecordDualRailResidualCounterexample(
    const KInductionProblem& subsetProblem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    DualRailResidualEngine engine,
    DualRailResidualProofState& proofState);

std::unordered_set<size_t> combinedStateSymbolSet(
    const KInductionProblem& problem) {
  // LCOV_DISABLED_START
  std::unordered_set<size_t> stateSymbols;
  // LCOV_DISABLED_STOP
  const auto combinedStateSymbols = problem.combinedStateSymbols();
  stateSymbols.reserve(combinedStateSymbols.size());
  stateSymbols.insert(combinedStateSymbols.begin(), combinedStateSymbols.end());
  return stateSymbols;
}

bool isInputOnlyOutputMismatchCandidate(
    const KInductionProblem& problem,
    size_t outputIndex,
    const std::unordered_set<size_t>& stateSymbols) {
  BoolExpr* outputBad = BoolExpr::simplify(BoolExpr::Xor(
      problem.observedOutputExprs0[outputIndex],
      problem.observedOutputExprs1[outputIndex]));
  if (outputBad == BoolExpr::createFalse()) {
    return false;
  }
  const auto support = outputBad->getSupportVars();
  for (const auto symbol : support) {
    if (stateSymbols.find(symbol) != stateSymbols.end()) {
      return false;
    }
  // LCOV_DISABLED_START
  }
  // LCOV_DISABLED_STOP
  return true;
}

std::optional<KInductionResult::CounterexampleWitness>
findInputOnlyFrameZeroResidualCounterexample(
    const KInductionProblem& problem,
    const std::vector<size_t>& outputIndices,
    KEPLER_FORMAL::Config::SolverType solverType) {
  if (!problem.usesDualRailStateEncoding || outputIndices.empty()) {
    return std::nullopt;  // LCOV_EXCL_LINE
  // LCOV_DISABLED_START
  }
  // LCOV_DISABLED_STOP

  const std::unordered_set<size_t> stateSymbols =
      combinedStateSymbolSet(problem);
  std::vector<size_t> inputOnlyOutputs;
  inputOnlyOutputs.reserve(outputIndices.size());
  for (const size_t outputIndex : outputIndices) {
    if (outputIndex >= problem.observedOutputExprs0.size() ||
        outputIndex >= problem.observedOutputExprs1.size()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (isInputOnlyOutputMismatchCandidate(
            problem, outputIndex, stateSymbols)) {
      inputOnlyOutputs.push_back(outputIndex);
    }
  }
  if (inputOnlyOutputs.empty()) {
    return std::nullopt;
  }

  // This is a witness-only guard for skipped residual top outputs. Restrict it
  // to frame-0 input/constant mismatches so stateful residuals do not pay to
  // materialize transition cones before the selected SEC engine.
  const KInductionProblem inputOnlyProblem =
      makeOutputSubsetProblem(problem, inputOnlyOutputs);
  return SEC::findFastBaseCounterexampleAtFrontier(
      inputOnlyProblem, solverType, 0);
}

std::optional<KInductionResult::CounterexampleWitness>
findSmallDualRailResidualConcreteCounterexample(
    const KInductionProblem& problem,
    const std::vector<size_t>& outputIndices,
    KEPLER_FORMAL::Config::SolverType solverType,
    size_t maxK) {
  if (!problem.usesDualRailStateEncoding || outputIndices.empty()) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }

  if (auto witness =
          findInputOnlyFrameZeroResidualCounterexample(
              problem, outputIndices, solverType);
      witness.has_value()) {
    return witness;
  }

  if (outputIndices.size() > kMaxDualRailResidualConcretePrecheckOutputs) {
    return std::nullopt;
  }

  for (const size_t outputIndex : outputIndices) {
    const KInductionProblem singleOutputProblem =
        makeOutputSubsetProblem(problem, {outputIndex});
    for (size_t depth = 0; depth <= maxK; ++depth) {
      if (auto witness = SEC::findBaseCounterexampleAtFrontier(
              singleOutputProblem, solverType, depth, maxK);
          witness.has_value()) {
        return witness; // LCOV_EXCL_LINE
      }
    }
  }
  return std::nullopt;
}

void recordDualRailResidualCounterexample(
    KInductionResult::CounterexampleWitness witness,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    DualRailResidualProofState& proofState) {
  KInductionResult witnessResult{
      KInductionStatus::Different, witness.badFrame, std::move(witness)};
  proofState.terminalResult = makeSecResult(
      SequentialEquivalenceStatus::Different,
      witnessResult.bound,
      formatCounterexampleWitness(witnessResult, model0, model1, top0, top1),
      outputCoverage,
      extractedBoundaryReports,
      witnessResult.witness);
}

void proveDualRailResidualOutputSet(
    const KInductionProblem& problem,
    const std::vector<size_t>& outputIndices,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    DualRailResidualEngine engine,
    bool runCounterexampleSweep,
    DualRailResidualProofState& proofState) {
  if (outputIndices.empty() || proofState.terminalResult.has_value()) {
    return;  // LCOV_EXCL_LINE
  }

  KInductionProblem subsetProblem =
      makeOutputSubsetProblem(problem, outputIndices);
  const bool useDeferredInductionResidualProof =
      subsetProblem.usesDualRailStateEncoding;
  if (useDeferredInductionResidualProof && runCounterexampleSweep &&
      findAndRecordDualRailResidualCounterexample( // LCOV_EXCL_LINE
          subsetProblem,
          maxK, // LCOV_EXCL_LINE
          solverType, // LCOV_EXCL_LINE
          model0, // LCOV_EXCL_LINE
          model1, // LCOV_EXCL_LINE
          top0, // LCOV_EXCL_LINE
          top1, // LCOV_EXCL_LINE
          outputCoverage, // LCOV_EXCL_LINE
          extractedBoundaryReports, // LCOV_EXCL_LINE
          engine, // LCOV_EXCL_LINE
          proofState)) { // LCOV_EXCL_LINE
    return; // LCOV_EXCL_LINE
  }
  if (useDeferredInductionResidualProof) {
    // Localized residual proofs should not spend max_k frontier checks on a
    // single hard rail output.  First ask whether the induction step closes; if
    // it does, validate the required concrete base prefix once below.
    subsetProblem.deferBaseCaseChecks = true;
  }
  if (isSecDiagEnabled() || secSummaryStatsEnabled()) {
    emitSecDiag(
        "SEC diag: dual-rail ", dualRailResidualEngineName(engine),
        " proving residual output batch size=", outputIndices.size());
  }

  if (useDeferredInductionResidualProof) {
    KInductionEngine residualEngine(subsetProblem, solverType);
    KInductionResult result = residualEngine.run(maxK);
    proofState.provedBound = std::max(proofState.provedBound, result.bound);
    if (result.status == KInductionStatus::Equivalent) {
      const size_t baseHorizon = result.bound == 0 ? 0 : result.bound - 1;
      const SEC::BaseCounterexampleCheckResult baseCheck =
          SEC::checkBaseCounterexampleWithFastValidation(
              subsetProblem, solverType, baseHorizon);
      if (baseCheck.status == SEC::BaseCounterexampleCheckStatus::Counterexample) {
        KInductionResult witnessResult{  // LCOV_EXCL_LINE
            KInductionStatus::Different,
            baseCheck.witness.has_value() ? baseCheck.witness->badFrame : baseHorizon,  // LCOV_EXCL_LINE
            baseCheck.witness};  // LCOV_EXCL_LINE
        proofState.terminalResult = makeSecResult(  // LCOV_EXCL_LINE
            SequentialEquivalenceStatus::Different,
            witnessResult.bound,  // LCOV_EXCL_LINE
            formatCounterexampleWitness(  // LCOV_EXCL_LINE
                witnessResult, model0, model1, top0, top1),  // LCOV_EXCL_LINE
            outputCoverage,  // LCOV_EXCL_LINE
            extractedBoundaryReports,
            witnessResult.witness);  // LCOV_EXCL_LINE
        return;
      }  // LCOV_EXCL_LINE
      if (baseCheck.status == SEC::BaseCounterexampleCheckStatus::NoCounterexample) {
        markDualRailResidualOutputsCovered(outputIndices, proofState);
        return;
      }
      if (outputIndices.size() == 1) {  // LCOV_EXCL_LINE
        markDualRailResidualOutputSkipped(  // LCOV_EXCL_LINE
            outputIndices.front(),  // LCOV_EXCL_LINE
            problem,  // LCOV_EXCL_LINE
            engine,  // LCOV_EXCL_LINE
            proofState,  // LCOV_EXCL_LINE
            std::string("dual-rail ") + dualRailResidualEngineName(engine) +  // LCOV_EXCL_LINE
                " base validation was inconclusive for this output");
        return;  // LCOV_EXCL_LINE
      }
    }
    if (result.status == KInductionStatus::Different) {
      proofState.terminalResult = makeSecResult(  // LCOV_EXCL_LINE
          SequentialEquivalenceStatus::Different,
          result.bound,  // LCOV_EXCL_LINE
          result.witness.has_value()  // LCOV_EXCL_LINE
              ? formatCounterexampleWitness(result, model0, model1, top0, top1)  // LCOV_EXCL_LINE
              : "Classic k-induction found a counterexample at k = " +  // LCOV_EXCL_LINE
                    std::to_string(result.bound),  // LCOV_EXCL_LINE
          outputCoverage,  // LCOV_EXCL_LINE
          extractedBoundaryReports,
          result.witness);  // LCOV_EXCL_LINE
      return;  // LCOV_EXCL_LINE
    }
  }

  if (outputIndices.size() > 1) {
    const size_t mid = outputIndices.size() / 2;
    std::vector<size_t> left(outputIndices.begin(), outputIndices.begin() + mid);
    std::vector<size_t> right(outputIndices.begin() + mid, outputIndices.end());
    proveDualRailResidualOutputSet(
        problem,
        left,
        maxK,
        solverType,
        model0,
        model1,
        top0,
        top1,
        outputCoverage,
        extractedBoundaryReports,
        engine,
        runCounterexampleSweep,
        proofState);
    proveDualRailResidualOutputSet(
        problem,
        right,
        maxK,
        solverType,
        model0,
        model1,
        top0,
        top1,
        outputCoverage,
        extractedBoundaryReports,
        engine,
        runCounterexampleSweep,
        proofState);
    return;
  }

  markDualRailResidualOutputSkipped(
      outputIndices.front(), problem, engine, proofState, "");
}

bool findAndRecordDualRailResidualCounterexample(
    const KInductionProblem& subsetProblem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    DualRailResidualEngine engine,
    DualRailResidualProofState& proofState) {
  if (!shouldRunDualRailResidualCounterexampleSweep(subsetProblem)) {
    return false;
  }

  if (auto witness =
          findDualRailResidualCounterexample(
              subsetProblem, solverType, maxK);
      witness.has_value()) {
    // Deferred residual proof shortcuts still owe the selected engine's
    // concrete top-output base search.  Check the whole residual once before
    // batching so real edits are caught without repeating the same wide query
    // for every bit of an equivalent bus.
    recordDualRailResidualCounterexample( // LCOV_EXCL_LINE
        std::move(*witness), // LCOV_EXCL_LINE
        model0, // LCOV_EXCL_LINE
        model1, // LCOV_EXCL_LINE
        top0, // LCOV_EXCL_LINE
        top1, // LCOV_EXCL_LINE
        outputCoverage, // LCOV_EXCL_LINE
        extractedBoundaryReports, // LCOV_EXCL_LINE
        proofState); // LCOV_EXCL_LINE
    return true; // LCOV_EXCL_LINE
  }
  return false;
}

std::optional<SequentialEquivalenceResult> proveDualRailResidualsWithSelectedEngine(
    const KInductionProblem& problem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    DualRailResidualEngine engine) {
  if (!problem.usesDualRailStateEncoding ||
      problem.observedOutputExprs0.empty()) {
    return std::nullopt;
  }

  // An output the passes proved has the obligation true: equivalent signals
  // have proved it without a state-space traversal (van Eijk, "Sequential
  // equivalence checking based on structural similarities", TCAD 2000). True
  // holds on every design, so the engine is not started for it.
  std::vector<size_t> provedByPasses;
  std::vector<size_t> residualOutputIndices;
  for (const size_t i : collectOutputsRequiringDualRailEngineProof(problem)) {
    const bool proved = i < problem.structurallyProvedOutputs.size() &&
                        problem.structurallyProvedOutputs[i];
    (proved ? provedByPasses : residualOutputIndices).push_back(i);
  }
  std::unordered_map<size_t, std::string> presetSkipReasons;
  if (problem.dualRailOutputSkipReasons.size() ==
      problem.observedOutputExprs0.size()) {
    for (size_t i = 0; i < problem.dualRailOutputSkipReasons.size(); ++i) {
      if (!problem.dualRailOutputSkipReasons[i].empty()) {
        presetSkipReasons.emplace(i, problem.dualRailOutputSkipReasons[i]); // LCOV_EXCL_LINE
      }  // LCOV_EXCL_LINE
    }
  }
  if (residualOutputIndices.empty() && provedByPasses.empty()) {
    if (!presetSkipReasons.empty()) {  // LCOV_EXCL_LINE
      std::vector<bool> coveredOutputs(problem.observedOutputExprs0.size(), false); // LCOV_EXCL_LINE
      const OutputCoverageSelection partialCoverage =
          buildCoverageWithDualRailOutputSkips(  // LCOV_EXCL_LINE
              outputCoverage,  // LCOV_EXCL_LINE
              problem,  // LCOV_EXCL_LINE
              coveredOutputs,  // LCOV_EXCL_LINE
              presetSkipReasons);
      return makeSecResult(  // LCOV_EXCL_LINE
          SequentialEquivalenceStatus::Inconclusive,
          0,
          "Dual-rail output skips left no selected-engine obligation",  // LCOV_EXCL_LINE
          partialCoverage,
          extractedBoundaryReports);  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    return std::nullopt; // LCOV_EXCL_LINE
  }

  DualRailResidualProofState proofState;
  proofState.coveredOutputs.assign(problem.observedOutputExprs0.size(), false);
  proofState.skipReasons = presetSkipReasons;
  markDualRailResidualOutputsCovered(provedByPasses, proofState);

  if (auto witness = findSmallDualRailResidualConcreteCounterexample(
          problem, residualOutputIndices, solverType, maxK);
      witness.has_value()) {
    recordDualRailResidualCounterexample(
        std::move(*witness),
        model0,
        model1,
        top0,
        top1,
        outputCoverage,
        extractedBoundaryReports,
        proofState);
    return proofState.terminalResult;
  }

  if (shouldSkipLargeDualRailResidualProofSurface(
          problem, residualOutputIndices.size(), engine)) {
    emitSecDiag( // LCOV_EXCL_LINE
        "SEC diag: dual-rail ", dualRailResidualEngineName(engine), // LCOV_EXCL_LINE
        " skipping large residual surface outputs=",
        residualOutputIndices.size(), // LCOV_EXCL_LINE
        " state_symbols=",
        problem.dualRailStatePairs.size() * 2); // LCOV_EXCL_LINE
    const std::string reason =
        std::string("dual-rail ") + dualRailResidualEngineName(engine) + // LCOV_EXCL_LINE
        " residual skipped for large rail-state surface";
    const OutputCoverageSelection partialCoverage =
        buildCoverageSkippingOutputIndices( // LCOV_EXCL_LINE
            outputCoverage, problem, residualOutputIndices, reason); // LCOV_EXCL_LINE
    return makeSecResult( // LCOV_EXCL_LINE
        SequentialEquivalenceStatus::Inconclusive,
        0,
        "Dual-rail residual surface exceeded selected-engine proof limits", // LCOV_EXCL_LINE
        partialCoverage,
        extractedBoundaryReports); // LCOV_EXCL_LINE
  } // LCOV_EXCL_LINE

  if (!residualOutputIndices.empty()) {
    const KInductionProblem residualProblem =
        makeOutputSubsetProblem(problem, residualOutputIndices);
    if (findAndRecordDualRailResidualCounterexample(
            residualProblem,
            maxK,
            solverType,
            model0,
            model1,
            top0,
            top1,
            outputCoverage,
            extractedBoundaryReports,
            engine,
            proofState)) {
      return proofState.terminalResult; // LCOV_EXCL_LINE
    }
    for (const auto& [firstOutput, endOutput] :
         buildSupportBoundedOutputBatches(
             residualProblem,
             defaultOutputBatchingLimitsForProblem(residualProblem))) {
      std::vector<size_t> batchOutputIndices;
      batchOutputIndices.reserve(endOutput - firstOutput);
      for (size_t i = firstOutput; i < endOutput; ++i) {
        batchOutputIndices.push_back(residualOutputIndices[i]);
      }
      proveDualRailResidualOutputSet(
          problem,
          batchOutputIndices,
          maxK,
          // LCOV_DISABLED_START
          solverType,
          model0,
          model1,
          top0,
          // LCOV_DISABLED_STOP
          top1,
          // LCOV_DISABLED_START
          outputCoverage,
          // LCOV_DISABLED_STOP
          extractedBoundaryReports,
          engine,
          /*runCounterexampleSweep=*/false,
          proofState);
      if (proofState.terminalResult.has_value()) {
        return proofState.terminalResult;  // LCOV_EXCL_LINE
      }
    }
  }

  const size_t coveredCount = static_cast<size_t>(std::count(
      proofState.coveredOutputs.begin(), proofState.coveredOutputs.end(), true));
  const OutputCoverageSelection finalCoverage =
      buildCoverageWithDualRailOutputSkips(
          outputCoverage, problem, proofState.coveredOutputs,
          proofState.skipReasons);
  if (coveredCount == 0) {
    return makeSecResult(
        SequentialEquivalenceStatus::Inconclusive,
        proofState.provedBound,
        std::string("Dual-rail ") +
            dualRailResidualEngineName(engine) +
            " did not prove any output",
        finalCoverage,
        extractedBoundaryReports);
  }

  if (coveredCount != proofState.coveredOutputs.size()) {
    return makeSecResult(
        SequentialEquivalenceStatus::PartiallyProved,
        proofState.provedBound,
        std::string("Dual-rail ") + dualRailResidualEngineName(engine) +
            " proved " + std::to_string(coveredCount) + " of " +
            std::to_string(proofState.coveredOutputs.size()) +
            " observed outputs; remaining outputs are inconclusive",
        finalCoverage,
        extractedBoundaryReports);
  }

  return makeSecResult(
      SequentialEquivalenceStatus::Equivalent,
      proofState.provedBound,
      "",
      finalCoverage,
      extractedBoundaryReports);
}

OutputBatchingLimits dualRailPdrOutputBatchingLimits(
    OutputBatchingLimits defaultLimits) {
  // Keep the production default conservative, but allow diagnostics/regressions
  // to test a broad all-output dual-rail PDR slice without editing code.
  // LCOV_DISABLED_START
  defaultLimits.maxOutputBatchSize = secStrategySizeLimitFromEnv(
  // LCOV_DISABLED_STOP
      "KEPLER_SEC_DUAL_RAIL_OUTPUT_BATCH_SIZE",
      defaultLimits.maxOutputBatchSize);
  defaultLimits.outputBatchSupportLimit = secStrategySizeLimitFromEnv(
      "KEPLER_SEC_DUAL_RAIL_OUTPUT_BATCH_SUPPORT_LIMIT",
      defaultLimits.outputBatchSupportLimit);
  return defaultLimits;
}

void appendExtractedBoundaryReports(
    const SequentialDesignModel& model,
    const char* designPrefix,
    std::vector<ExtractedBoundaryReportEntry>& reports) {
  std::map<std::string, ExtractedBoundaryReportEntry> reportsBySignal;

  auto ensureEntry = [&](const SignalKey& key) -> ExtractedBoundaryReportEntry& {
    const auto signal = describeSecSignalKey(model, key);
    auto [it, _] = reportsBySignal.try_emplace(signal);
    it->second.design = designPrefix;
    it->second.signal = signal;
    if (const auto skipIt = model.connectivitySkipInfoByKey.find(key);
        skipIt != model.connectivitySkipInfoByKey.end()) {
      it->second.connectivitySkip = describeConnectivitySkipInfo(skipIt->second);
    }
    return it->second;
  };

  auto addRole = [&](const SignalKey& key, const char* role) {
    auto& entry = ensureEntry(key);
    appendUniqueRole(entry.roles, role);
  };

  // Boundary terms describe the original top interface for diagnostics.
  for (const auto& key : model.topInputKeys) {
    addRole(key, "top_input");
  }
  for (const auto& key : model.topOutputKeys) {
    addRole(key, "top_output");
  }
  reports.reserve(reports.size() + reportsBySignal.size());
  for (auto& [_, entry] : reportsBySignal) {
    reports.push_back(std::move(entry));
  }
}

SequentialDesignModel extractSecDesign(naja::NL::SNLDesign* top,
                                       const char* extractedMessage,
                                       bool secDiagEnabled,
                                       const BoundaryPairs& pairs,
                                       size_t side) {
  // LCOV_DISABLED_START
  SequentialDesignModel model = SequentialDesignModel::extract(
      top, pairs, side, /*clockLevels=*/true, /*clockEdgesApart=*/false, {}, true);
  // LCOV_DISABLED_STOP
  logSecDiagLine(secDiagEnabled, extractedMessage);
  return model;
}

AlignedSecInterface alignSecInterface(const SequentialDesignModel& model0,
                                      const SequentialDesignModel& model1,
                                      bool secDiagEnabled) {
  AlignedSecInterface aligned;
  logSecDiagLine(secDiagEnabled, "SEC diag: aligning inputs/outputs");

  aligned.inputs = alignSignalsByName(
      model0.environmentInputs,
      model0.displayNameByKey,
      model1.environmentInputs,
      model1.displayNameByKey,
      "environment input");
  const auto alignedAllOutputs = alignSignalsByName(
      model0.allObservedOutputs,
      model0.displayNameByKey,
      model1.allObservedOutputs,
      model1.displayNameByKey,
      "observed output");
  aligned.outputCoverage =
      selectCoveredObservedOutputs(alignedAllOutputs, model0, model1);
  aligned.outputs = aligned.outputCoverage.checkedOutputs;
  if (aligned.outputs.names.empty()) {
    return aligned;
  }

  if (secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: checked_outputs=%zu total_outputs=%zu skipped=%zu\n",
        aligned.outputs.names.size(),
        aligned.outputCoverage.totalOutputs,
        aligned.outputCoverage.skippedOutputs.size());
    fflush(stderr);
  }

  // SEC equivalence is only a top-terminal contract.  Internal/opaque boundary
  // terms remain useful for coverage diagnostics, but they must not become
  // proof outputs.  Keep the coverage-selected top outputs here; re-aligning
  // the raw extractor-visible list would reintroduce stale or one-sided skipped
  // outputs after selectCoveredObservedOutputs already removed them.

  return aligned;
}

SharedSecSymbolSpace buildSharedSecSymbolSpace(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const AlignedSignals& alignedInputs,
    const AlignedSignals& alignedOutputs) {
  SharedSecSymbolSpace symbolSpace;
  symbolSpace.problem.environmentInputNames = alignedInputs.names;
  symbolSpace.problem.observedOutputNames = alignedOutputs.names;
  symbolSpace.problem.originalObservedOutputCount = alignedOutputs.names.size();

  size_t nextSymbol = 2;
  assignSymbols(
      model0.stateBits,
      symbolSpace.state0Symbols,
      symbolSpace.problem.allSymbols,
      nextSymbol);
  assignSymbols(
      model1.stateBits,
      symbolSpace.state1Symbols,
      symbolSpace.problem.allSymbols,
      nextSymbol);

  for (size_t i = 0; i < alignedInputs.names.size(); ++i) {
    const size_t symbol = nextSymbol++;
    symbolSpace.inputSymbols0.emplace(alignedInputs.keys0[i], symbol);
    symbolSpace.inputSymbols1.emplace(alignedInputs.keys1[i], symbol);
    symbolSpace.problem.allSymbols.push_back(symbol);
    symbolSpace.problem.inputSymbols.push_back(symbol);
  }

  for (const auto& key : model0.stateBits) {
    symbolSpace.problem.state0Symbols.push_back(symbolSpace.state0Symbols.at(key));
  }
  for (const auto& key : model1.stateBits) {
    symbolSpace.problem.state1Symbols.push_back(symbolSpace.state1Symbols.at(key));
  }

  for (const auto& relation : model0.complementedStateRelations) {
    if (symbolSpace.state0Symbols.find(relation.primaryKey) !=
            symbolSpace.state0Symbols.end() &&
        symbolSpace.state0Symbols.find(relation.complementedKey) !=
            symbolSpace.state0Symbols.end()) {
      symbolSpace.problem.complementedStatePairs0.emplace_back(
          symbolSpace.state0Symbols.at(relation.primaryKey),
          symbolSpace.state0Symbols.at(relation.complementedKey));
    }
  }
  for (const auto& relation : model1.complementedStateRelations) {
    if (symbolSpace.state1Symbols.find(relation.primaryKey) !=
            symbolSpace.state1Symbols.end() &&
        symbolSpace.state1Symbols.find(relation.complementedKey) !=
            symbolSpace.state1Symbols.end()) {
      symbolSpace.problem.complementedStatePairs1.emplace_back(
          symbolSpace.state1Symbols.at(relation.primaryKey),
          symbolSpace.state1Symbols.at(relation.complementedKey));
    }
  }

  symbolSpace.localToCombined0 = buildLocalToCombinedMap(
      model0, symbolSpace.inputSymbols0, symbolSpace.state0Symbols);
  symbolSpace.localToCombined1 = buildLocalToCombinedMap(
      model1, symbolSpace.inputSymbols1, symbolSpace.state1Symbols);
  return symbolSpace;
}

size_t nextUnusedProofSymbol(const KInductionProblem& problem) {
  size_t nextSymbol = 2;
  for (const auto symbol : problem.allSymbols) {
    nextSymbol = std::max(nextSymbol, symbol + 1);
  }
  return nextSymbol;
}

BoolExpr* remapSecFormulaStrict(
    BoolExpr* root,
    const std::unordered_map<size_t, size_t>& symbolMap,
    std::unordered_map<BoolExpr*, BoolExpr*>& memo) {
  if (root == nullptr) {
    return nullptr;  // LCOV_EXCL_LINE
  }
  if (auto it = memo.find(root); it != memo.end()) {
    return it->second;
  }

  struct StackFrame {
    BoolExpr* expr = nullptr;
    bool visited = false;
  };

  std::vector<StackFrame> stack;
  stack.push_back({root, false});
  while (!stack.empty()) {
    const StackFrame current = stack.back();
    stack.pop_back();
    BoolExpr* node = current.expr;
    if (node == nullptr || memo.find(node) != memo.end()) {
      continue;  // LCOV_EXCL_LINE
    }

    if (node->getOp() == Op::VAR) {
      const size_t id = node->getId();
      const auto mappedIt = symbolMap.find(id);
      if (id >= 2 && mappedIt == symbolMap.end()) {
        throw std::runtime_error(
            "SEC formula contains unpublished internal support v" +
            std::to_string(id));
      }
      const size_t mapped = id < 2 ? id : mappedIt->second;
      memo.emplace(node, BoolExpr::Var(mapped));
      continue;
    }

    if (!current.visited) {
      stack.push_back({node, true});
      if (node->getRight() != nullptr) {
        stack.push_back({node->getRight(), false});
      }
      if (node->getLeft() != nullptr) {
        stack.push_back({node->getLeft(), false});
      }
      continue;
    }

    BoolExpr* remapped = nullptr;
    switch (node->getOp()) {
      case Op::NOT:
        remapped = BoolExpr::Not(memo.at(node->getLeft()));
        break;
      case Op::AND:
        remapped =
            BoolExpr::And(memo.at(node->getLeft()), memo.at(node->getRight()));
        break;
      case Op::OR:
        remapped =
            BoolExpr::Or(memo.at(node->getLeft()), memo.at(node->getRight()));
        break;
      case Op::XOR:
        remapped =  // LCOV_EXCL_LINE
            BoolExpr::Xor(memo.at(node->getLeft()), memo.at(node->getRight()));  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
      case Op::NONE:  // LCOV_EXCL_LINE
      default:
        throw std::runtime_error("Unsupported BoolExpr operator in SEC remap");  // LCOV_EXCL_LINE
    }
    memo.emplace(node, remapped);
  }

  return memo.at(root);
}

RemappedSecExpressions remapSecExpressions(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const AlignedSignals& alignedOutputs,
    SharedSecSymbolSpace& symbolSpace,
    KInductionProblem& problem,
    bool remapTransitions,
    bool secDiagEnabled) {
  RemappedSecExpressions remapped;
  std::unordered_map<BoolExpr*, BoolExpr*> remapMemo0;
  std::unordered_map<BoolExpr*, BoolExpr*> remapMemo1;
  for (size_t i = 0; i < alignedOutputs.names.size(); ++i) {
    const auto& key0 = alignedOutputs.keys0[i];
    const auto& key1 = alignedOutputs.keys1[i];
    const auto remappedOutput0 = remapSecFormulaStrict(
        model0.observedOutputExprByKey.at(key0),
        symbolSpace.localToCombined0,
        remapMemo0);
    const auto remappedOutput1 = remapSecFormulaStrict(
        model1.observedOutputExprByKey.at(key1),
        symbolSpace.localToCombined1,
        remapMemo1);
    problem.observedOutputExprs0.push_back(remappedOutput0);
    problem.observedOutputExprs1.push_back(remappedOutput1);
  }
  logSecDiagLine(secDiagEnabled, "SEC diag: remapped observed outputs");

  if (remapTransitions) {
    for (const auto& key : model0.stateBits) {
      remapped.next0.emplace(
          key,
          remapSecFormulaStrict(
              model0.nextStateExprByStateKey.at(key),
              symbolSpace.localToCombined0,
              remapMemo0));
    }
    for (const auto& key : model1.stateBits) {
      remapped.next1.emplace(
          key,
          remapSecFormulaStrict(
              model1.nextStateExprByStateKey.at(key),
              symbolSpace.localToCombined1,
              remapMemo1));
    }
    logSecDiagLine(secDiagEnabled, "SEC diag: remapped next-state formulas");
  } else {
    logSecDiagLine(
        secDiagEnabled,
        "SEC diag: deferred next-state formula remapping");
  }
  return remapped;
}

void attachLazyTransitions(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state0Symbols,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state1Symbols,
    std::unordered_map<size_t, size_t>&& localToCombined0,
    std::unordered_map<size_t, size_t>&& localToCombined1,
    KInductionProblem& problem) {
  auto store = std::make_shared<LazyTransitionStore>();
  store->localToCombinedByDesign[0] = std::move(localToCombined0);
  store->localToCombinedByDesign[1] = std::move(localToCombined1);
  store->sourceByStateSymbol.reserve(model0.stateBits.size() + model1.stateBits.size());
  store->remappedByStateSymbol.reserve(model0.stateBits.size() + model1.stateBits.size());
  store->remapMemoByDesign[0].reserve(model0.stateBits.size());
  store->remapMemoByDesign[1].reserve(model1.stateBits.size());

  for (const auto& key : model0.stateBits) {
    const auto symbolIt = state0Symbols.find(key);
    const auto exprIt = model0.nextStateExprByStateKey.find(key);
    if (symbolIt == state0Symbols.end() ||
        exprIt == model0.nextStateExprByStateKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    store->sourceByStateSymbol.emplace(
        symbolIt->second, LazyTransitionSource{0, exprIt->second});
  }
  for (const auto& key : model1.stateBits) {
    const auto symbolIt = state1Symbols.find(key);
    const auto exprIt = model1.nextStateExprByStateKey.find(key);
    if (symbolIt == state1Symbols.end() ||
        exprIt == model1.nextStateExprByStateKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    store->sourceByStateSymbol.emplace(
        symbolIt->second, LazyTransitionSource{1, exprIt->second});
  }
  problem.lazyTransitions = std::move(store);
}

DualRailSymbolPair allocateDualRailStateSymbols(
    KInductionProblem& problem,
    size_t& nextSymbol) {
  const DualRailSymbolPair rails{nextSymbol++, nextSymbol++};
  problem.allSymbols.push_back(rails.mayBeOne);
  problem.allSymbols.push_back(rails.mayBeZero);
  return rails;
}

void addDualRailStateAssignment(
    std::vector<std::pair<size_t, bool>>& assignments,
    const DualRailSymbolPair& rails,
    std::optional<bool> value) {
  if (value.has_value()) {
    assignments.emplace_back(rails.mayBeOne, *value);
    assignments.emplace_back(rails.mayBeZero, !*value);
    return;
  }

  // Resetless X is represented as the set {0,1}: both possible-value rails
  // are true.  This follows the dual-rail/ternary encoding from the SEC BMC
  // paper and avoids choosing one arbitrary boot value.
  assignments.emplace_back(rails.mayBeOne, true);
  assignments.emplace_back(rails.mayBeZero, true);
}

std::optional<bool> lookupStateValue(
    const std::unordered_map<SignalKey, bool, SignalKeyHash>& values,
    const SignalKey& key) {
  const auto valueIt = values.find(key);
  if (valueIt == values.end()) {
    return std::nullopt;
  }
  return valueIt->second;
}

void addDualRailInitialAssignments(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash>& railsByKey,
    KInductionProblem& problem) {
  for (const auto& key : model.stateBits) {
    const auto rails = railsByKey.at(key);
    const auto value = lookupStateValue(model.initialStateValueByKey, key);
    addDualRailStateAssignment(problem.initialStateAssignments, rails, value);
    problem.initializedStateCount += 2;
  }
}

void addDualRailEqualityPairs(
    const AlignedSignals& equalities,
    const std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash>& rails0,
    const std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash>& rails1,
    std::vector<std::pair<size_t, size_t>>& targetPairs) {
  for (size_t i = 0; i < equalities.names.size(); ++i) {
    const auto lhs = rails0.at(equalities.keys0[i]); // LCOV_EXCL_LINE
    const auto rhs = rails1.at(equalities.keys1[i]); // LCOV_EXCL_LINE
    targetPairs.emplace_back(lhs.mayBeOne, rhs.mayBeOne); // LCOV_EXCL_LINE
    targetPairs.emplace_back(lhs.mayBeZero, rhs.mayBeZero); // LCOV_EXCL_LINE
  } // LCOV_EXCL_LINE
}

void addDualRailComplementStateEqualities(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, DualRailSymbolPair, SignalKeyHash>& railsByKey,
    std::vector<std::pair<size_t, size_t>>& targetPairs) {
  for (const auto& relation : model.complementedStateRelations) {
    const auto primaryIt = railsByKey.find(relation.primaryKey); // LCOV_EXCL_LINE
    const auto complementedIt = railsByKey.find(relation.complementedKey); // LCOV_EXCL_LINE
    if (primaryIt == railsByKey.end() || complementedIt == railsByKey.end()) { // LCOV_EXCL_LINE
      continue;  // LCOV_EXCL_LINE
    }
    // QN is the Boolean complement of Q, so its possible-one rail is the same
    // as Q's possible-zero rail, and vice versa. This is an in-design
    // structural fact, not a relation between the two SEC designs.
    targetPairs.emplace_back( // LCOV_EXCL_LINE
        complementedIt->second.mayBeOne, primaryIt->second.mayBeZero); // LCOV_EXCL_LINE
    targetPairs.emplace_back( // LCOV_EXCL_LINE
        complementedIt->second.mayBeZero, primaryIt->second.mayBeOne); // LCOV_EXCL_LINE
  }
}

void allocateDualRailStateMaps(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    KInductionProblem& problem,
    size_t& nextSymbol,
    DualRailStateSymbolMaps& maps) {
  maps.state0ByKey.reserve(model0.stateBits.size());
  maps.state1ByKey.reserve(model1.stateBits.size());
  maps.localState0BySymbol.reserve(model0.stateBits.size());
  maps.localState1BySymbol.reserve(model1.stateBits.size());

  for (const auto& key : model0.stateBits) {
    const auto rails = allocateDualRailStateSymbols(problem, nextSymbol);
    maps.state0ByKey.emplace(key, rails);
    maps.localState0BySymbol.emplace(model0.inputVarByKey.at(key), rails);
    problem.dualRailStatePairs.push_back(rails);
    problem.state0Symbols.push_back(rails.mayBeOne);
    problem.state0Symbols.push_back(rails.mayBeZero);
  }
  for (const auto& key : model1.stateBits) {
    const auto rails = allocateDualRailStateSymbols(problem, nextSymbol);
    maps.state1ByKey.emplace(key, rails);
    maps.localState1BySymbol.emplace(model1.inputVarByKey.at(key), rails);
    problem.dualRailStatePairs.push_back(rails);
    problem.state1Symbols.push_back(rails.mayBeOne);
    problem.state1Symbols.push_back(rails.mayBeZero);
  }
}

void attachLazyDualRailTransitions(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const DualRailStateSymbolMaps& maps,
    std::unordered_map<size_t, size_t>&& localToCombined0,
    std::unordered_map<size_t, size_t>&& localToCombined1,
    KInductionProblem& problem) {
  auto store = std::make_shared<LazyTransitionStore>();
  store->localToCombinedByDesign[0] = std::move(localToCombined0);
  store->localToCombinedByDesign[1] = std::move(localToCombined1);
  store->dualRailStateByLocalSymbolByDesign[0] = maps.localState0BySymbol;
  store->dualRailStateByLocalSymbolByDesign[1] = maps.localState1BySymbol;

  for (const auto& key : model0.stateBits) {
    const auto rails = maps.state0ByKey.at(key);
    BoolExpr* expr = model0.nextStateExprByStateKey.at(key);
    store->sourceByStateSymbol.emplace(
        rails.mayBeOne,
        LazyTransitionSource{0, expr, LazyTransitionRail::DualRailOne});
    store->sourceByStateSymbol.emplace(
        rails.mayBeZero,
        LazyTransitionSource{0, expr, LazyTransitionRail::DualRailZero});
  }
  for (const auto& key : model1.stateBits) {
    const auto rails = maps.state1ByKey.at(key);
    BoolExpr* expr = model1.nextStateExprByStateKey.at(key);
    store->sourceByStateSymbol.emplace(
        rails.mayBeOne,
        LazyTransitionSource{1, expr, LazyTransitionRail::DualRailOne});
    store->sourceByStateSymbol.emplace(
        rails.mayBeZero,
        LazyTransitionSource{1, expr, LazyTransitionRail::DualRailZero});
  }
  problem.lazyTransitions = std::move(store);
}

// Fills in memoryCells and memoryReadData for the design with the state symbols
// `symbols`, which has one or two for each state bit.
void noteMemorySymbols(const SequentialDesignModel& model, const std::vector<size_t>& symbols,
                       KInductionProblem& problem) {
  if (model.memoryCells.empty()) {
    return;
  }
  std::unordered_set<size_t> cellVars;
  for (const auto& key : model.stateBits) {
    if (model.memoryCells.contains(key)) {
      cellVars.insert(model.inputVarByKey.at(key));
    }
  }
  const auto isReadData = [&](const SignalKey& key) {
    if (model.memoryReadRegisters.contains(key) || SequentialDesignModel::isUnknownOfMemory(key)) {
      return true;
    }
    const auto& support = model.nextStateExprByStateKey.at(key)->getSupportVars();
    return std::any_of(support.begin(), support.end(),
                       [&](size_t var) { return cellVars.contains(var); });
  };
  const size_t width = symbols.size() / std::max<size_t>(model.stateBits.size(), 1);
  for (size_t i = 0; i < model.stateBits.size(); ++i) {
    auto* noted = model.memoryCells.contains(model.stateBits[i]) ? &problem.memoryCells
                  : isReadData(model.stateBits[i])               ? &problem.memoryReadData
                                                                 : nullptr;
    for (size_t rail = 0; noted != nullptr && rail < width; ++rail) {
      noted->insert(symbols.at(width * i + rail));
    }
  }
}

// Turns a lazily remapped problem into one whose transitions are all
// materialized, as an engine that reads them directly needs.
void materializeLazyTransitions(KInductionProblem& problem) {
  if (problem.lazyTransitions == nullptr) {
    return;
  }
  const TransitionExprResolver transitions(problem);
  const auto& sources = problem.lazyTransitions->sourceByStateSymbol;
  for (size_t symbol : problem.state0Symbols) {
    if (sources.contains(symbol)) {
      problem.transitions0.emplace_back(symbol, transitions.at(symbol));
    }
  }
  for (size_t symbol : problem.state1Symbols) {
    if (sources.contains(symbol)) {
      problem.transitions1.emplace_back(symbol, transitions.at(symbol));
    }
  }
  problem.lazyTransitions.reset();
  problem.inductionTransitionSupportCache.reset();
}

BoolExpr* buildDualRailBinaryDefinedExpr(const DualRailBoolExpr& value) {
  // In the paper's encoding, 01 and 10 are binary values while 11 is X.
  // Legal-state constraints separately exclude the empty value 00.
  return BoolExpr::simplify(
      BoolExpr::Xor(value.mayBeOne, value.mayBeZero));
}

struct DualRailOutputProperties {
  BoolExpr* guardedEquality = nullptr;
  BoolExpr* strictEquality = nullptr;
};

DualRailOutputProperties buildDualRailOutputProperties(
    const DualRailBoolExpr& value0,
    const DualRailBoolExpr& value1) {
  BoolExpr* bothValuesDefined = BoolExpr::simplify(BoolExpr::And(
      buildDualRailBinaryDefinedExpr(value0),
      buildDualRailBinaryDefinedExpr(value1)));
  BoolExpr* strictEquality = BoolExpr::simplify(BoolExpr::And(
      makeEqualityExpr(value0.mayBeOne, value1.mayBeOne),
      makeEqualityExpr(value0.mayBeZero, value1.mayBeZero)));
  // Steady-state dual-rail SEC ignores cycles where either value is X and
  // rejects only opposite binary values (Khasidashvili and Hanna, "SAT-based
  // methods for sequential hardware equivalence verification without
  // synchronization", ENTCS 89(4), 2003, section 6.1: steady-state
  // equivalence compares the outputs only where both have binary values). An
  // output that is never known in both designs in the same cycle therefore
  // holds with nothing compared; findStartState() leaves such an output out
  // before the proof. Strict rail equality remains metadata for
  // shared exact query surfaces.
  BoolExpr* binaryMismatch = BoolExpr::And(
      bothValuesDefined,
      BoolExpr::Xor(value0.mayBeOne, value1.mayBeOne));
  return {
      BoolExpr::simplify(BoolExpr::Not(binaryMismatch)),
      strictEquality};
}

const char* pdrStatusName(PDRStatus status) {
  switch (status) {
    case PDRStatus::Equivalent:
      return "equivalent";
    case PDRStatus::Different:
      return "different";
    case PDRStatus::Inconclusive:
    default:
      return "inconclusive";
  }
}

constexpr PDRQueryLimits kDualRailPdrBatchProbeLimits{
    /*predecessorConflictLimit=*/10 * 1000,
    /*predecessorDecisionLimit=*/150 * 1000,
    /*blockingConflictLimit=*/10 * 1000,
    /*blockingDecisionLimit=*/150 * 1000,
    /*predecessorEncodingNodeLimit=*/5 * 1000 * 1000,
    /*predecessorNodeHintTargetLimit=*/512};

// Per-call limits alone still allow one hard output to issue thousands of
// expensive CaDiCaL queries. Four full predecessor allowances give a singleton
// room to block several hard obligations while bounding its cumulative work.
constexpr size_t kDefaultDualRailPdrSingletonConflictBudget =
    1000 * 1000;
constexpr size_t kDefaultDualRailPdrSingletonDecisionBudget =
    40 * 1000 * 1000;
// CaDiCaL ticks count clause-cache-line work, bounding propagation-heavy
// queries that can do little visible decision or conflict work.
constexpr size_t kDefaultDualRailPdrSingletonTickBudget =
    500 * 1000 * 1000;
// A design with few outputs shares the allowance a design with this many
// outputs has in total, up to the scale below: the hardest of the 18 sv2v gcd
// outputs proves at about 90M decisions and 850M ticks.
constexpr size_t kDualRailPdrSingletonBudgetOutputs = 100;
constexpr size_t kDualRailPdrSingletonBudgetMaxScale = 5;
// Treat multi-output runs as bounded scheduling probes. They may still prove
// the whole conjunction, but a hard one is split into smaller exact properties
// instead of monopolizing the complete PDR budget.
constexpr size_t kDualRailPdrBatchPredecessorQueryLimit = 1000;

PDRResult runPdrOutputBatch(const PDREngine& engine,
                            size_t maxFrames,
                            BoolExpr* property,
                            size_t outputCount,
                            size_t engineOutputCount,
                            bool boundSingletonCadicalWork) {
  if (outputCount != 1) {
    // A broad UNKNOWN only schedules exact child properties. Full per-query
    // limits are reserved for singleton leaves, so failed probes cannot
    // dominate them.
    return engine.run(maxFrames, property, kDualRailPdrBatchProbeLimits);
  }
  if (!boundSingletonCadicalWork) {
    return engine.run(maxFrames, property);
  }

  const size_t scale = std::clamp<size_t>(
      kDualRailPdrSingletonBudgetOutputs / std::max<size_t>(engineOutputCount, 1),
      1, kDualRailPdrSingletonBudgetMaxScale);
  SATSolverWrapper::CadicalWorkBudget budget(
      secStrategySizeLimitFromEnv(
          "KEPLER_SEC_PDR_DUAL_RAIL_SINGLETON_CONFLICT_BUDGET",
          scale * kDefaultDualRailPdrSingletonConflictBudget),
      secStrategySizeLimitFromEnv(
          "KEPLER_SEC_PDR_DUAL_RAIL_SINGLETON_DECISION_BUDGET",
          scale * kDefaultDualRailPdrSingletonDecisionBudget),
      secStrategySizeLimitFromEnv(
          "KEPLER_SEC_PDR_DUAL_RAIL_SINGLETON_TICK_BUDGET",
          scale * kDefaultDualRailPdrSingletonTickBudget));
  PDRResult result;
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
    result = engine.run(maxFrames, property);
  }
  if (pdrStrategyStatsEnabled()) {
    emitSecDiag(
        "SEC PDR stats: singleton CaDiCaL cumulative budget ",
        "conflicts=", budget.conflictsUsed(), "/", budget.conflictLimit(),
        " decisions=", budget.decisionsUsed(), "/", budget.decisionLimit(),
        " ticks=", budget.ticksUsed(), "/", budget.tickLimit(),
        " exhausted=", budget.exhausted() ? 1 : 0);
  }
  return result;
}

// Checks the outputs of a batch in one goal with the register pairs that were
// guessed, every pair as "never opposite known values". A pair is part of
// what is proved and is never assumed, so a wrong guess can only keep the goal
// from being proved. When the engine finds the goal violated, the pairs that
// fail within that many frames are dropped and the rest is tried again
// (Seufert and Scholl, "Certified sequential sweep without unrolling", 2026,
// whose refinement this is). If none fails, an output does, and the batch is
// different once the solver has the counterexample. False when the batch is
// not decided this way; it then takes its usual course.
bool decidePdrBatchWithRegisterPairs(
    const KInductionProblem& batchProblem,
    Config::SolverType solverType,
    size_t maxFrames,
    const std::shared_ptr<PDRExactInitCache>& exactInitCache,
    std::vector<CompatibleRegisterPair>& pairs,
    PDRResult& result) {
  while (!pairs.empty()) {
    BoolExpr* goal = batchProblem.property;
    for (const auto& pair : pairs) {
      for (const auto& [first, second] : pair) {
        goal = BoolExpr::And(
            goal, BoolExpr::Or(BoolExpr::Var(first), BoolExpr::Var(second)));
      }
    }
    const PDREngine engine(
        batchProblem, solverType, kDualRailPdrBatchPredecessorQueryLimit, exactInitCache);
    result = engine.run(maxFrames, goal, kDualRailPdrBatchProbeLimits);
    if (isSecDiagEnabled()) {
      emitSecDiag(
          "SEC diag: PDR goal with register pairs=",
          pairs.size(),
          " status=",
          pdrStatusName(result.status),
          " bound=",
          result.bound);
    }
    if (result.status != PDRStatus::Different) {
      return result.status == PDRStatus::Equivalent;
    }
    const size_t tried = pairs.size();
    pairs = withoutRefutedRegisterPairs(
        batchProblem, pairs, result.bound + 1, solverType);
    if (pairs.size() == tried) {
      return SEC::findBaseCounterexampleAtFrontier(
                 batchProblem, solverType, result.bound, result.bound)
          .has_value();
    }
  }
  return false;
}

void applyInitialStateAssignments(
    const std::unordered_map<SignalKey, bool, SignalKeyHash>& initialValues,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& stateSymbols,
    BoolExpr*& initialCondition,
    KInductionProblem& problem) {
  for (const auto& [key, value] : initialValues) {
    const auto symbolIt = stateSymbols.find(key);
    if (symbolIt == stateSymbols.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    BoolExpr* literal = BoolExpr::Var(symbolIt->second);
    initialCondition = BoolExpr::And(
        initialCondition, value ? literal : BoolExpr::Not(literal));
    // Keep the unit reset/init facts separately from the monolithic
    // initial-condition formula.  The k-induction base solver can then encode
    // only the init values for state bits that are in the current COI, instead
    // of dragging the whole design reset cone into every output proof.
    problem.initialStateAssignments.emplace_back(symbolIt->second, value);
    ++problem.initializedStateCount;
  }
}

void integrateInitialState(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state0Symbols,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state1Symbols,
    KInductionProblem& problem) {
  BoolExpr* initialCondition = BoolExpr::createTrue();
  applyInitialStateAssignments(
      model0.initialStateValueByKey, state0Symbols, initialCondition, problem);
  applyInitialStateAssignments(
      model1.initialStateValueByKey, state1Symbols, initialCondition, problem);
  problem.totalStateCount =
      problem.state0Symbols.size() + problem.state1Symbols.size();
  if (problem.hasExplicitInitialState()) {
    problem.initialCondition = BoolExpr::simplify(initialCondition);
  }
}

void buildSecPropertiesAndTransitions(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const AlignedSignals& alignedOutputs,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state0Symbols,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& state1Symbols,
    const RemappedSecExpressions& remapped,
    KInductionProblem& problem,
    bool secDiagEnabled) {
  if (problem.lazyTransitions == nullptr) {
    for (const auto& key : model0.stateBits) {
      problem.transitions0.emplace_back(state0Symbols.at(key), remapped.next0.at(key));
    }
    for (const auto& key : model1.stateBits) {
      problem.transitions1.emplace_back(state1Symbols.at(key), remapped.next1.at(key));
    }
  }

  BoolExpr* property = BoolExpr::createTrue();
  BoolExpr* inductionCore = BoolExpr::createTrue();

  BoolExpr* inductionProperty = inductionCore;
  problem.dualRailOutputSkipReasons.clear();
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    const auto outputEquality = makeEqualityExpr(
        problem.observedOutputExprs0[i], problem.observedOutputExprs1[i]);
    property = BoolExpr::And(property, outputEquality);
    if (secDiagEnabled) {
      fprintf(  // LCOV_EXCL_LINE
          stderr,  // LCOV_EXCL_LINE
          "SEC diag: output requires engine proof index=%zu name=%s\n",
          i,  // LCOV_EXCL_LINE
          alignedOutputs.names[i].c_str());  // LCOV_EXCL_LINE
      fflush(stderr);  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    // LCOV_DISABLED_START
    inductionProperty = BoolExpr::And(inductionProperty, outputEquality);
  }


// LCOV_DISABLED_STOP
  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  // LCOV_DISABLED_START
  problem.inductionProperty = BoolExpr::simplify(inductionProperty);
  problem.inductionBad = BoolExpr::simplify(BoolExpr::Not(problem.inductionProperty));
  // LCOV_DISABLED_STOP
  problem.description = "SEC property with aligned observed outputs";
  // LCOV_DISABLED_STOP
  logSecDiagLine(secDiagEnabled, "SEC diag: built SEC and induction properties");

// LCOV_DISABLED_START

  if (secDiagEnabled || secSummaryStatsEnabled()) {
    printf(
    // LCOV_DISABLED_STOP
        "SEC summary: property_is_true=%d induction_property_is_true=%d "
        "bad_is_false=%d induction_bad_is_false=%d\n",
        problem.property == BoolExpr::createTrue(),
        problem.inductionProperty == BoolExpr::createTrue(),
        problem.bad == BoolExpr::createFalse(),
        problem.inductionBad == BoolExpr::createFalse());
    fflush(stdout);
  }
}

KInductionProblem buildDualRailSecProblem(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    // LCOV_DISABLED_START
    const AlignedSignals& alignedInputs,
    const AlignedSignals& alignedOutputs,
    SharedSecSymbolSpace& symbolSpace,
    // LCOV_DISABLED_STOP
    bool useLazyTransitionRemapping,
    bool secDiagEnabled) {
  KInductionProblem problem;
  problem.environmentInputs = alignedInputs.keys0;
  problem.environmentInputNames = symbolSpace.problem.environmentInputNames;
  problem.inputSymbols = symbolSpace.problem.inputSymbols;
  problem.allSymbols = symbolSpace.problem.inputSymbols;
  problem.usesDualRailStateEncoding = true;

  size_t nextSymbol = nextUnusedProofSymbol(symbolSpace.problem);
  DualRailStateSymbolMaps railMaps;
  allocateDualRailStateMaps(model0, model1, problem, nextSymbol, railMaps);
  problem.totalStateCount =
      problem.state0Symbols.size() + problem.state1Symbols.size();
  addDualRailComplementStateEqualities(
      model0, railMaps.state0ByKey, problem.sameFrameStateEqualityPairs0);
  addDualRailComplementStateEqualities(
      model1, railMaps.state1ByKey, problem.sameFrameStateEqualityPairs1);

// LCOV_DISABLED_START

  addDualRailInitialAssignments(model0, railMaps.state0ByKey, problem);
  addDualRailInitialAssignments(model1, railMaps.state1ByKey, problem);
  // LCOV_DISABLED_STOP
  // The rail-valued initial predicate is represented as structured unit
  // facts in initialStateAssignments.  Keep initialCondition non-null so the
  // existing base-case encoders enter their structured-init path without
  // materializing a huge duplicate conjunction over every rail.
  problem.initialCondition = BoolExpr::createTrue();

// LCOV_DISABLED_START

  SecDualRailVariableMapper mapper0(
      railMaps.localState0BySymbol,
      symbolSpace.localToCombined0);
  SecDualRailVariableMapper mapper1(
      railMaps.localState1BySymbol,
      symbolSpace.localToCombined1);
  std::unordered_map<BoolExpr*, DualRailBoolExpr> memo0;
  std::unordered_map<BoolExpr*, DualRailBoolExpr> memo1;

  BoolExpr* inductionCore = BoolExpr::createTrue();

// LCOV_DISABLED_START

  BoolExpr* property = BoolExpr::createTrue();
  // LCOV_DISABLED_STOP
  problem.dualRailOutputStrictEqualityExprs.clear();
  problem.dualRailOutputStrictEqualityExprs.reserve(
      alignedOutputs.names.size());
  problem.dualRailOutputSkipReasons.clear();
  problem.dualRailOutputSkipReasons.reserve(alignedOutputs.names.size());
  for (size_t i = 0; i < alignedOutputs.names.size(); ++i) {
    const auto out0 = buildDualRailBoolExpr(
        model0.observedOutputExprByKey.at(alignedOutputs.keys0[i]),
        mapper0,
        memo0);
    const auto out1 = buildDualRailBoolExpr(
        model1.observedOutputExprByKey.at(alignedOutputs.keys1[i]),
        mapper1,
        memo1);

    const auto outputProperties =
        buildDualRailOutputProperties(out0, out1);
    // LCOV_DISABLED_START
    // Keep batching/reporting aligned to real top outputs.  The rail pair is a
    // single ternary output value, so its may-one and may-zero equalities are
    // LCOV_DISABLED_STOP
    // one SEC obligation rather than two independent output bits.
    problem.observedOutputNames.push_back(alignedOutputs.names[i]);
    // LCOV_DISABLED_START
    problem.observedOutputExprs0.push_back(outputProperties.guardedEquality);
    problem.observedOutputExprs1.push_back(BoolExpr::createTrue());
    problem.dualRailOutputStrictEqualityExprs.push_back(
        outputProperties.strictEquality);
    problem.dualRailObservedOutputs0.push_back(out0);
    problem.dualRailObservedOutputs1.push_back(out1);
    // LCOV_DISABLED_STOP
    // Dual-rail strategy construction only builds obligations.  The selected
    // engine must prove each top output; no side implication query can mark it
    // covered before PDR, IMC, or k-induction runs.
    if (secDiagEnabled) {
      fprintf(
          stderr,
          "SEC diag: dual-rail output requires engine proof: %s\n",
          alignedOutputs.names[i].c_str());
      fflush(stderr);
    }
    problem.dualRailOutputSkipReasons.emplace_back();
    property = BoolExpr::And(property, outputProperties.guardedEquality);
  // LCOV_DISABLED_START
  }
  // LCOV_DISABLED_STOP

  if (useLazyTransitionRemapping) {
    attachLazyDualRailTransitions(
        model0,
        model1,
        railMaps,
        std::move(symbolSpace.localToCombined0),
        std::move(symbolSpace.localToCombined1),
        problem);
  } else {
    for (const auto& key : model0.stateBits) {
      const auto rails = railMaps.state0ByKey.at(key);
      const auto next = buildDualRailBoolExpr(
          // LCOV_DISABLED_START
          model0.nextStateExprByStateKey.at(key), mapper0, memo0);
          // LCOV_DISABLED_STOP
      problem.transitions0.emplace_back(rails.mayBeOne, next.mayBeOne);
      problem.transitions0.emplace_back(rails.mayBeZero, next.mayBeZero);
    }
    for (const auto& key : model1.stateBits) {
      const auto rails = railMaps.state1ByKey.at(key);
      const auto next = buildDualRailBoolExpr(
          model1.nextStateExprByStateKey.at(key), mapper1, memo1);
      problem.transitions1.emplace_back(rails.mayBeOne, next.mayBeOne);
      problem.transitions1.emplace_back(rails.mayBeZero, next.mayBeZero);
    }
  }

  BoolExpr* inductionProperty = inductionCore;
  inductionProperty = BoolExpr::And(inductionProperty, property);

  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  problem.inductionProperty = BoolExpr::simplify(inductionProperty);
  problem.inductionBad = BoolExpr::simplify(BoolExpr::Not(problem.inductionProperty));
  problem.description =
      "SEC dual-rail steady-state property with aligned observed outputs";

  if (secDiagEnabled || secSummaryStatsEnabled()) {
    printf(
        "SEC summary: encoding=dual_rail_steady rail_state_bits=%zu "
        "rail_outputs=%zu "
        "dual_rail_state_relation_pairs=%zu\n",
        problem.totalStateCount,
        problem.observedOutputExprs0.size(),
        problem.sameFrameStateEqualityPairs0.size() +
            problem.sameFrameStateEqualityPairs1.size());
    fflush(stdout);
  }

  return problem;
}

const char* describeSecEngine(SecEngine secEngine) {
  switch (secEngine) {
    case SecEngine::Pdr:
      return "pdr engine";
    case SecEngine::Imc:
      return "imc engine";
    case SecEngine::KInduction:
      return "classic k-induction engine";
    case SecEngine::Bmc:
      return "bmc engine";
    default:
      return "pdr engine";  // LCOV_EXCL_LINE
  }
}

void emitSecEngineProofProgress(
    const KInductionProblem& problem,
    const std::string& engineLabel,
    size_t provenOutputCount) {
  // Keep proof-progress wording in the SEC layer so engines only report proof
  // data and future engines can share the same diagnostic style.
  for (const std::string& line : detail::buildSecEngineProofProgressDiagLines(
           engineLabel,
           problem.observedOutputNames,
           problem.observedOutputExprs0.size(),
           provenOutputCount)) {
    emitSecDiag(line);
  }
}

void setSecEngineProofProgress(
    SequentialEquivalenceResult& result,
    const KInductionProblem& problem,
    const std::string& engineLabel,
    size_t provenOutputCount) {
  result.proofProgress = detail::buildSecEngineProofProgress(
      engineLabel,
      problem.observedOutputNames,
      problem.observedOutputExprs0.size(),
      provenOutputCount);
}

void setExactSecEngineProofProgress(
    SequentialEquivalenceResult& result,
    const KInductionProblem& problem,
    const std::string& engineLabel,
    const std::vector<bool>& coveredOutputs) {
  SequentialEquivalenceProofProgress progress;
  progress.engineLabel = engineLabel;
  progress.totalOutputs = coveredOutputs.size();
  progress.provenOutputs = static_cast<size_t>(
      std::count(coveredOutputs.begin(), coveredOutputs.end(), true));
  for (size_t outputIndex = 0; outputIndex < coveredOutputs.size();
       ++outputIndex) {
    if (!coveredOutputs[outputIndex]) {
      progress.unprovenOutputs.push_back(
          {outputIndex, outputNameForProblemIndex(problem, outputIndex)});
    }
  }
  result.proofProgress = std::move(progress);
}

SequentialEquivalenceResult runPdrSecEngine(
    // LCOV_DISABLED_START
    const KInductionProblem& problem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    // LCOV_DISABLED_STOP
    const OutputCoverageSelection& outputCoverage,
    // LCOV_DISABLED_START
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    size_t queryLimit,
    bool buildTrace) {
// LCOV_DISABLED_STOP
  const std::vector<size_t> dualRailEngineOutputIndices =
      // LCOV_DISABLED_START
      collectOutputsRequiringDualRailEngineProof(problem);
  std::unordered_map<size_t, std::string> presetDualRailSkipReasons;
  if (problem.dualRailOutputSkipReasons.size() ==
      problem.observedOutputExprs0.size()) {
      // LCOV_DISABLED_STOP
    for (size_t i = 0; i < problem.dualRailOutputSkipReasons.size(); ++i) {
      // LCOV_DISABLED_START
      if (!problem.dualRailOutputSkipReasons[i].empty()) {
        presetDualRailSkipReasons.emplace(i, problem.dualRailOutputSkipReasons[i]); // LCOV_EXCL_LINE
      } // LCOV_EXCL_LINE
    }
  }
  if (problem.usesDualRailStateEncoding && dualRailEngineOutputIndices.empty()) {
    std::vector<bool> coveredOutputs(problem.observedOutputExprs0.size(), false); // LCOV_EXCL_LINE
    const OutputCoverageSelection partialCoverage =
        buildCoverageWithDualRailOutputSkips( // LCOV_EXCL_LINE
            outputCoverage, // LCOV_EXCL_LINE
            problem, // LCOV_EXCL_LINE
            coveredOutputs,
            presetDualRailSkipReasons);
    return makeSecResult( // LCOV_EXCL_LINE
        SequentialEquivalenceStatus::Inconclusive,
        0,
        "Dual-rail PDR has no selected-engine output obligation to prove", // LCOV_EXCL_LINE
        partialCoverage,
        extractedBoundaryReports); // LCOV_EXCL_LINE
  } // LCOV_EXCL_LINE

  // Split wide SEC conjunctions into exact output obligations. Each PDR run
  // still uses the complete transition system and exact F[0].
  // LCOV_DISABLED_STOP
  //
  // Keep PDR batches bounded. A resource-limited dual-rail batch is split
  // recursively, and only singleton leaves receive the full query budget.
  constexpr size_t kMinOutputsForBatchedPdrProof = 129;
  constexpr OutputBatchingLimits kPdrOutputBatchingLimits{32, 1024};
  constexpr OutputBatchingLimits kDualRailPdrOutputBatchingLimits{128, 8192};
  const OutputBatchingLimits pdrOutputBatchingLimits =
      // LCOV_DISABLED_START
      problem.usesDualRailStateEncoding ? dualRailPdrOutputBatchingLimits(
      // LCOV_DISABLED_STOP
                                              kDualRailPdrOutputBatchingLimits)
                                        // LCOV_DISABLED_START
                                        : kPdrOutputBatchingLimits;
                                        // LCOV_DISABLED_STOP
  // LCOV_DISABLED_START
  struct PdrOutputBatch {
    size_t firstOutput = 0;
    size_t endOutput = 0;
  // LCOV_DISABLED_START
  };
  std::vector<PdrOutputBatch> outputBatches;
  const bool useSupportBoundedPdrBatches =
      problem.usesDualRailStateEncoding ||
      // LCOV_DISABLED_STOP
      problem.observedOutputExprs0.size() >= kMinOutputsForBatchedPdrProof;  // LCOV_EXCL_LINE
  // LCOV_DISABLED_START
  if (!useSupportBoundedPdrBatches) {
    // Batching protects very wide SEC/PDR properties from broad bad-state
    // queries. On medium designs, each tiny batch repeats the same frame and
    // transition setup, so prove one conjunction slice and reserve batching
    // for BlackParrot/AES-scale output counts.
    outputBatches.push_back({0, problem.observedOutputExprs0.size()});  // LCOV_EXCL_LINE
    // LCOV_DISABLED_STOP
  } else {  // LCOV_EXCL_LINE
    for (const auto& [firstOutput, endOutput] :
         buildSupportBoundedOutputBatches(problem, pdrOutputBatchingLimits)) {
      outputBatches.push_back({firstOutput, endOutput});
    }
  }
  std::vector<bool> pdrCoveredOutputs =
      makeInitialPdrCoveredOutputs(problem);
  std::unordered_map<size_t, std::string> pdrSkippedOutputReasons =
      presetDualRailSkipReasons;
  size_t provedBound = 0;
  bool stopAfterInconclusiveBatch = false;
  bool reachedMaxK = false;
  std::optional<size_t> searchedSteps;
  size_t outputsAtQueryLimit = 0;
  std::shared_ptr<PDRExactInitCache> exactInitCache;
  if (problem.usesDualRailStateEncoding) {
    exactInitCache =
        std::make_shared<PDRExactInitCache>(problem, solverType);
  }
  // Every output is in one goal with the guessed register pairs: a batch that
  // was split because it stayed open is not tried that way again. All these
  // goals share the work one output is allowed, so they cannot hold up a
  // design they do not suit.
  std::vector<CompatibleRegisterPair> registerPairs =
      problem.guessedCompatibleRegisters;
  size_t outputsTriedWithRegisterPairs = 0;
  SATSolverWrapper::CadicalWorkBudget registerPairBudget(
      kDefaultDualRailPdrSingletonConflictBudget,
      kDefaultDualRailPdrSingletonDecisionBudget,
      kDefaultDualRailPdrSingletonTickBudget);
  KInductionProblem exactBatchProblem = problem;
  for (size_t batchIndex = 0; batchIndex < outputBatches.size(); ++batchIndex) {
    const auto [firstOutput, endOutput] = outputBatches[batchIndex];
    configureOutputBatchProblem(
        exactBatchProblem, problem, firstOutput, endOutput);
    if (isSecDiagEnabled()) {
      // Output batches may split after an inconclusive result. Record the live
      // range so one fully diagnostic performance run identifies the slow PDR
      // slice without changing batching or proof order.
      emitSecDiag(
          "SEC diag: PDR steady-state check begin index=",
          batchIndex,
          " pending_batches=",
          outputBatches.size(),
          " output_range=",
          firstOutput,
          "..",
          endOutput);
    }
    PDRResult pdrResult;
    // A batch whose outputs the passes all proved has the obligation true:
    // equivalent signals have proved these outputs without a state-space
    // traversal (van Eijk, "Sequential equivalence checking based on
    // structural similarities", TCAD 2000). True holds on every design, so
    // the engine, whose start formula alone is costly on a large design, is
    // not started for it.
    const auto& closedOutputs = problem.structurallyProvedOutputs;
    const bool nothingToProve =
        closedOutputs.size() == problem.observedOutputExprs0.size() &&
        std::find(closedOutputs.begin() + firstOutput,
                  closedOutputs.begin() + endOutput,
                  false) == closedOutputs.begin() + endOutput &&
        exactBatchProblem.property == BoolExpr::createTrue();
    if (nothingToProve) {
      pdrResult = {PDRStatus::Equivalent, 0};
    }
    bool decidedWithRegisterPairs = nothingToProve;
    if (!nothingToProve && firstOutput >= outputsTriedWithRegisterPairs &&
        !registerPairs.empty() && !registerPairBudget.exhausted()) {
      outputsTriedWithRegisterPairs = endOutput;
      SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(registerPairBudget);
      decidedWithRegisterPairs = decidePdrBatchWithRegisterPairs(
          exactBatchProblem, solverType, maxK, exactInitCache, registerPairs,
          pdrResult);
    }
    if (!decidedWithRegisterPairs) {
      const size_t outputCount = endOutput - firstOutput;
      const size_t predecessorQueryLimit =
          problem.usesDualRailStateEncoding && outputCount > 1
              ? kDualRailPdrBatchPredecessorQueryLimit
              : queryLimit;
      PDREngine pdrEngine(
          exactBatchProblem,
          solverType,
          predecessorQueryLimit,
          exactInitCache);
      pdrResult = runPdrOutputBatch(
          pdrEngine, maxK, exactBatchProblem.property,
          outputCount,
          dualRailEngineOutputIndices.size(),
          problem.usesDualRailStateEncoding);
    }
    releasePdrBatchAllocatorPages();
    if (isSecDiagEnabled()) {
      emitSecDiag(
          "SEC diag: PDR steady-state check end index=",
          batchIndex,
          " output_range=",
          firstOutput,
          "..",
          endOutput,
          " status=",
          pdrStatusName(pdrResult.status),
          " bound=",
          pdrResult.bound);
    }
    switch (pdrResult.status) {
      case PDRStatus::Equivalent:
        provedBound = std::max(provedBound, pdrResult.bound);
        markPdrOutputRangeCovered(
            pdrCoveredOutputs,
            pdrSkippedOutputReasons,
            firstOutput,
            endOutput);
        break;
      case PDRStatus::Different: {
        // This is the last depth that is asked, so no later one is searched.
        KInductionResult witnessResult{
            KInductionStatus::Different,
            pdrResult.bound,
            buildTrace ? SEC::findBaseCounterexampleAtFrontier(
                             exactBatchProblem, solverType, pdrResult.bound, pdrResult.bound)
                       : std::nullopt};
        const std::string reason =
            witnessResult.witness.has_value()
                ? formatCounterexampleWitness(
                      witnessResult, model0, model1, top0, top1)
                : "Exact PDR found a defined-value counterexample at k = " +
                      std::to_string(pdrResult.bound);
        return makeSecResult(
            SequentialEquivalenceStatus::Different,
            pdrResult.bound,
            reason,
            outputCoverage,
            extractedBoundaryReports,
            witnessResult.witness);
      }
      case PDRStatus::Inconclusive:
      default:
        provedBound = std::max(provedBound, pdrResult.bound);
        if (problem.usesDualRailStateEncoding) {
          if (endOutput - firstOutput > 1) {
            const size_t midOutput =
                firstOutput + (endOutput - firstOutput) / 2;
            outputBatches.insert(
                outputBatches.begin() +
                    static_cast<std::ptrdiff_t>(batchIndex + 1),
                {PdrOutputBatch{firstOutput, midOutput},
                 PdrOutputBatch{midOutput, endOutput}});
            break;
          }
          outputsAtQueryLimit += pdrResult.queryLimit ? 1 : 0;
          markPdrOutputRangeSkipped(
              pdrCoveredOutputs,
              pdrSkippedOutputReasons,
              firstOutput,
              endOutput,
              "dual-rail PDR steady-state proof was inconclusive");
          break;
        }
        for (size_t outputIndex = 0;
             outputIndex < pdrCoveredOutputs.size();
             ++outputIndex) {
          if (!pdrCoveredOutputs[outputIndex]) {
            pdrSkippedOutputReasons.emplace(
                outputIndex, "exact PDR proof was inconclusive");
          }
        }
        reachedMaxK = pdrResult.frameLimit;
        // Stopped at its work limit in frame `bound`: every earlier frame had
        // no bad state left.
        if (reachedMaxK || pdrResult.bound != 0) {
          searchedSteps = pdrResult.bound - (reachedMaxK ? 0 : 1);
        }
        stopAfterInconclusiveBatch = true;
        break;
    }
    if (stopAfterInconclusiveBatch) {
      break;
    }
  }

  {
    const OutputCoverageSelection finalCoverage =
        buildCoverageWithDualRailOutputSkips(
            outputCoverage, problem, pdrCoveredOutputs, pdrSkippedOutputReasons);
    const size_t coveredOutputCount = static_cast<size_t>(
        std::count(pdrCoveredOutputs.begin(), pdrCoveredOutputs.end(), true));
    if (finalCoverage.checkedOutputs.names.empty()) {
      const OutputCoverageSelection& noProofCoverage =
          problem.usesDualRailStateEncoding ? finalCoverage : outputCoverage;
      auto result = makeSecResult(
          SequentialEquivalenceStatus::Inconclusive,
          provedBound,
          problem.usesDualRailStateEncoding
              ? "Exact dual-rail PDR did not prove any observed output"
              : "Exact PDR did not prove any observed output",
          noProofCoverage,
          extractedBoundaryReports);
      result.reachedMaxK = reachedMaxK;
      result.searchedSteps = searchedSteps;
      result.outputsAtQueryLimit = outputsAtQueryLimit;
      return result;
    }
    if (coveredOutputCount != pdrCoveredOutputs.size()) {
      auto result = makeSecResult(
          SequentialEquivalenceStatus::PartiallyProved,
          provedBound,
          std::string("Exact ") +
              (problem.usesDualRailStateEncoding ? "dual-rail " : "") +
              "PDR proved " +
              std::to_string(coveredOutputCount) + " of " +
              std::to_string(pdrCoveredOutputs.size()) +
              " observed outputs; remaining outputs are inconclusive",
          finalCoverage,
          extractedBoundaryReports);
      result.outputsAtQueryLimit = outputsAtQueryLimit;
      return result;
    }
    return makeSecResult(
        SequentialEquivalenceStatus::Equivalent,
        provedBound,
        "",
        finalCoverage,
        extractedBoundaryReports);
  }

}

SequentialEquivalenceResult runKInductionSecEngine(
    const KInductionProblem& problem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    bool searchOnly = false) {
  if (auto dualRailResult = proveDualRailResidualsWithSelectedEngine(
          problem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports,
          DualRailResidualEngine::KInduction);
      dualRailResult.has_value()) {
    return *dualRailResult;
  }

  KInductionEngine engine(problem, solverType);
  const auto result = searchOnly ? engine.search(maxK) : engine.run(maxK);
  switch (result.status) {
    case KInductionStatus::Equivalent:
      return makeSecResult(
          SequentialEquivalenceStatus::Equivalent,
          result.bound,
          "",
          outputCoverage,
          extractedBoundaryReports);
    case KInductionStatus::Different:
      return makeSecResult(
          SequentialEquivalenceStatus::Different,
          result.bound,
          result.witness.has_value()
              ? formatCounterexampleWitness(result, model0, model1, top0, top1)
              : "Classic k-induction found a counterexample at k = " +  // LCOV_EXCL_LINE
                    std::to_string(result.bound),  // LCOV_EXCL_LINE
          outputCoverage,
          extractedBoundaryReports,
          result.witness);
    case KInductionStatus::Inconclusive:
    default: {
      // Honor the selected SEC engine.  KI must not silently invoke PDR as a
      // secondary prover; callers can rerun with sec_engine=pdr if desired.
      auto secResult = makeSecResult(
          SequentialEquivalenceStatus::Inconclusive,
          result.bound,
          "Reached max_k without a proof or counterexample",
          outputCoverage,
          extractedBoundaryReports);
      if (result.frameLimit) {
        secResult.reachedMaxK = true;
        secResult.searchedSteps = result.bound;
      }
      return secResult;
    }
  }
}

SequentialEquivalenceResult finishDualRailImcProof(
    const KInductionProblem& problem,
    const IMCResult& guardedResult,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports) {
  DualRailResidualProofState proofState;
  proofState.coveredOutputs.assign(
      problem.observedOutputExprs0.size(), false);
  proofState.provedBound = guardedResult.bound;

  std::vector<bool> guardedCoveredOutputs(
      problem.observedOutputExprs0.size(),
      guardedResult.status == IMCStatus::Equivalent);
  if (guardedResult.coveredOutputs.size() == guardedCoveredOutputs.size()) {
    guardedCoveredOutputs = guardedResult.coveredOutputs;
  }

  std::vector<size_t> provedOutputIndices;
  provedOutputIndices.reserve(static_cast<size_t>(std::count(
      guardedCoveredOutputs.begin(), guardedCoveredOutputs.end(), true)));
  for (size_t outputIndex = 0;
       outputIndex < problem.observedOutputExprs0.size();
       ++outputIndex) {
    if (problem.dualRailOutputSkipReasons.size() ==
            problem.observedOutputExprs0.size() &&
        !problem.dualRailOutputSkipReasons[outputIndex].empty()) {
      proofState.skipReasons.emplace(
          outputIndex, problem.dualRailOutputSkipReasons[outputIndex]);
      continue;
    }
    // On a large design the engine proves each output by itself. An output
    // the passes proved carries a true obligation there: it is proved whether
    // or not the engine reached it before it stopped at another one.
    const bool provedByPasses =
        problem.usesLargeDualRailImc() &&
        outputIndex < problem.structurallyProvedOutputs.size() &&
        problem.structurallyProvedOutputs[outputIndex];
    if (guardedCoveredOutputs[outputIndex] || provedByPasses) {
      provedOutputIndices.push_back(outputIndex);
    } else {
      proofState.skipReasons.emplace(
          outputIndex,
          "dual-rail IMC steady-state proof was inconclusive");
    }
  }

  markDualRailResidualOutputsCovered(provedOutputIndices, proofState);

  const size_t coveredCount = static_cast<size_t>(std::count(
      proofState.coveredOutputs.begin(),
      proofState.coveredOutputs.end(),
      true));
  const OutputCoverageSelection finalCoverage =
      buildCoverageWithDualRailOutputSkips(
          outputCoverage,
          problem,
          proofState.coveredOutputs,
          proofState.skipReasons);
  SequentialEquivalenceStatus status = SequentialEquivalenceStatus::Equivalent;
  std::string reason;
  if (coveredCount == 0) {
    status = SequentialEquivalenceStatus::Inconclusive;
    reason = "Dual-rail IMC did not prove any observed output";
  } else if (coveredCount != proofState.coveredOutputs.size()) {
    status = SequentialEquivalenceStatus::PartiallyProved;
    reason =
        "Dual-rail IMC proved " + std::to_string(coveredCount) + " of " +
        std::to_string(proofState.coveredOutputs.size()) +
        " observed outputs; remaining outputs are inconclusive";
  }

  SequentialEquivalenceResult secResult = makeSecResult(
      status,
      proofState.provedBound,
      std::move(reason),
      finalCoverage,
      extractedBoundaryReports);
  setExactSecEngineProofProgress(
      secResult, problem, "IMC", proofState.coveredOutputs);
  return secResult;
}

SequentialEquivalenceResult runImcSecEngine(
    const KInductionProblem& problem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports) {
  // IMC must remain an interpolation-based engine.  Do not route dual-rail
  // residuals through the KI residual helper before the IMC engine runs.
  IMCEngine engine(problem, solverType);
  const auto result = engine.run(maxK);
  if (problem.usesDualRailStateEncoding &&
      result.status != IMCStatus::Different) {
    return finishDualRailImcProof(
        problem,
        result,
        outputCoverage,
        extractedBoundaryReports);
  }
  switch (result.status) {
    case IMCStatus::Equivalent: {
      emitSecEngineProofProgress(
          problem, "IMC", problem.observedOutputExprs0.size());
      SequentialEquivalenceResult secResult = makeSecResult(
          SequentialEquivalenceStatus::Equivalent,
          result.bound,
          "",
          outputCoverage,
          extractedBoundaryReports);
      setSecEngineProofProgress(
          secResult, problem, "IMC", problem.observedOutputExprs0.size());
      return secResult;
    }
    case IMCStatus::Different: {
      const KInductionResult witnessResult{  // LCOV_EXCL_LINE
          KInductionStatus::Different, result.bound, result.witness};  // LCOV_EXCL_LINE
      return makeSecResult(  // LCOV_EXCL_LINE
          SequentialEquivalenceStatus::Different,
          result.bound,  // LCOV_EXCL_LINE
          result.witness.has_value()  // LCOV_EXCL_LINE
              ? formatCounterexampleWitness(witnessResult, model0, model1, top0, top1)  // LCOV_EXCL_LINE
              : "IMC found a counterexample at k = " +  // LCOV_EXCL_LINE
                    std::to_string(result.bound),  // LCOV_EXCL_LINE
          outputCoverage,  // LCOV_EXCL_LINE
          extractedBoundaryReports,
          witnessResult.witness);  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    case IMCStatus::Inconclusive:
    default: {
      // Honor the selected SEC engine.  IMC must not silently invoke PDR as a
      // secondary prover; callers can rerun with sec_engine=pdr if desired.
      auto secResult = makeSecResult(
          SequentialEquivalenceStatus::Inconclusive,
          result.bound,
          "Reached max_k without a proof or counterexample",
          outputCoverage,
          extractedBoundaryReports);
      if (result.frameLimit) {
        secResult.reachedMaxK = true;
        secResult.searchedSteps = result.bound;
      }
      return secResult;
    }
  }
}

SequentialEquivalenceResult runSelectedSecEngine(
    SecEngine secEngine,
    const KInductionProblem& proofProblem,
    size_t maxK,
    KEPLER_FORMAL::Config::SolverType solverType,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    const OutputCoverageSelection& outputCoverage,
    const std::vector<ExtractedBoundaryReportEntry>& extractedBoundaryReports,
    size_t pdrQueryLimit,
    bool pdrTrace) {
  switch (secEngine) {
    case SecEngine::Pdr:
      return runPdrSecEngine(
          proofProblem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports,
          pdrQueryLimit,
          pdrTrace);
    case SecEngine::KInduction:
      return runKInductionSecEngine(
          proofProblem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports);
    case SecEngine::Bmc:
      return runKInductionSecEngine(
          proofProblem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports,
          /*searchOnly=*/true);
    case SecEngine::Imc:
      return runImcSecEngine(
          proofProblem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports);
    default:
      // Defensive fallback for corrupted enum values; public parsing rejects
      // unknown SEC engines before strategy construction.
      // LCOV_EXCL_START
      return runPdrSecEngine(
          proofProblem,
          maxK,
          solverType,
          model0,
          model1,
          top0,
          top1,
          outputCoverage,
          extractedBoundaryReports,
          pdrQueryLimit,
          pdrTrace);
      // LCOV_EXCL_STOP
  }
}

template <typename MapT>
void assignSymbols(const std::vector<SignalKey>& keys,
                   MapT& output,
                   std::vector<size_t>& allSymbols,
                   size_t& nextSymbol) {
  for (const auto& key : keys) {
    output.emplace(key, nextSymbol);
    allSymbols.push_back(nextSymbol);
    ++nextSymbol;
  }
}

std::unordered_map<size_t, size_t> buildLocalToCombinedMap(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& inputSymbols,
    const std::unordered_map<SignalKey, size_t, SignalKeyHash>& stateSymbols) {
  // Each design is extracted independently, so its BoolExpr variables must be
  // rewritten into a single shared symbol space before we can compare them.
  std::unordered_map<size_t, size_t> localToCombined;
  for (const auto& [key, localVar] : model.inputVarByKey) {
    if (auto it = inputSymbols.find(key); it != inputSymbols.end()) {
      localToCombined.emplace(localVar, it->second);
      continue;
    }
    if (auto it = stateSymbols.find(key); it != stateSymbols.end()) {
      localToCombined.emplace(localVar, it->second);
    }
  }
  return localToCombined;
}

}  // namespace

namespace detail {

SequentialEquivalenceProofProgress buildSecEngineProofProgress(
    const std::string& engineLabel,
    const std::vector<std::string>& observedOutputNames,
    size_t totalOutputCount,
    size_t provenOutputCount) {
  SequentialEquivalenceProofProgress progress;
  progress.engineLabel = engineLabel;
  progress.provenOutputs = std::min(provenOutputCount, totalOutputCount);
  progress.totalOutputs = totalOutputCount;
  progress.unprovenOutputs.reserve(totalOutputCount - progress.provenOutputs);
  for (size_t output = progress.provenOutputs; output < totalOutputCount;
       ++output) {
    progress.unprovenOutputs.push_back(
        {output,
         output < observedOutputNames.size() ? observedOutputNames[output]
                                             : std::string("<unknown>")}); // LCOV_EXCL_LINE
  }
  return progress;
}

std::vector<std::string> buildSecEngineProofProgressDiagLines(
    const std::string& engineLabel,
    const std::vector<std::string>& observedOutputNames,
    size_t totalOutputCount,
    size_t provenOutputCount) {
  const SequentialEquivalenceProofProgress progress =
      buildSecEngineProofProgress(
          engineLabel,
          observedOutputNames,
          totalOutputCount,
          provenOutputCount);
  std::vector<std::string> lines;
  lines.reserve(1 + progress.unprovenOutputs.size());

  std::ostringstream summary;
  summary << "SEC diag: SEC " << progress.engineLabel
          << " proven outputs: " << progress.provenOutputs << "/"
          << progress.totalOutputs;
  lines.push_back(summary.str());

  for (const SequentialEquivalenceUnprovenOutput& output :
       progress.unprovenOutputs) {
    std::ostringstream line;
    line << "SEC diag: SEC " << progress.engineLabel
         << " not proven output[" << output.index << "]=" << output.name;
    lines.push_back(line.str());
  }
  return lines;
}

}  // namespace detail

SequentialEquivalenceStrategy::SequentialEquivalenceStrategy(
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    KEPLER_FORMAL::Config::SolverType solverType,
    SecEngine secEngine,
    SecEncoding encoding,
    SecResetSpec resetSpec,
    Btor2ExportOptions exportOptions)
    : top0_(top0),
      top1_(top1),
      solverType_(solverType),
      secEngine_(secEngine),
      encoding_(encoding),
      resetSpec_(std::move(resetSpec)),
      exportOptions_(std::move(exportOptions)) {
  if (exportOptions_.dumpOnly && !exportOptions_.enabled()) {
    throw std::invalid_argument("BTOR2 dump-only requires an export path");
  }
}

SequentialEquivalenceResult SequentialEquivalenceStrategy::run(size_t maxK) const {
  const bool secDiagEnabled = std::getenv("KEPLER_SEC_DIAG") != nullptr;
  logSecDiagLine(secDiagEnabled, "SEC diag: start run");
  if (!boundaryPairs_.empty()) {
    const BoundarySelection left(top0_, boundaryPairs_, 0);
    const BoundarySelection right(top1_, boundaryPairs_, 1);
    validateBoundaryInterfaces(left.getPorts(), right.getPorts());
  }

  // Phase 1: extract both designs into the normalized SEC model used by every
  // downstream engine. If either side cannot be modeled soundly, stop before we
  // spend time aligning interfaces or building proof problems.
  const auto model0 =
      extractSecDesign(top0_, "SEC diag: extracted design0", secDiagEnabled,
                       boundaryPairs_, 0);
  if (model0.hasUnsupportedFeatures()) {
    std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports;
    appendExtractedBoundaryReports(model0, "design0", extractedBoundaryReports);
    return makeSecResult(
        SequentialEquivalenceStatus::Unsupported,
        0,
        joinReasons(model0.unsupportedReasons),
        OutputCoverageSelection{},
        extractedBoundaryReports);
  }

  const auto model1 =
      extractSecDesign(top1_, "SEC diag: extracted design1", secDiagEnabled,
                       boundaryPairs_, 1);
  return runExtractedModels(model0, model1, maxK);
}

namespace {

// Keeps only the outputs named in `names`, as if the designs had no other.
void keepOutputs(AlignedSecInterface& aligned,
                 const std::unordered_set<std::string>& names) {
  AlignedSignals kept;
  for (size_t i = 0; i < aligned.outputs.names.size(); ++i) {
    if (names.contains(aligned.outputs.names[i])) {
      kept.names.push_back(aligned.outputs.names[i]);
      kept.keys0.push_back(aligned.outputs.keys0[i]);
      kept.keys1.push_back(aligned.outputs.keys1[i]);
    }
  }
  aligned.outputs = std::move(kept);
  aligned.outputCoverage = {};
  aligned.outputCoverage.checkedOutputs = aligned.outputs;
  aligned.outputCoverage.totalOutputs = aligned.outputs.names.size();
}

// The outputs of `part` that its proof closed.
size_t provedOutputCount(const SequentialEquivalenceResult& part) {
  if (part.proofProgress.has_value()) {
    return part.proofProgress->provenOutputs;
  }
  return part.status == SequentialEquivalenceStatus::Equivalent ||
                 part.status == SequentialEquivalenceStatus::PartiallyProved
             ? part.coveredOutputs
             : 0;
}

}  // namespace

static std::string listed(const std::vector<std::string>& names) {
  constexpr size_t kShownOutputs = 8;
  std::string text;
  for (size_t i = 0; i < names.size() && i < kShownOutputs; ++i) {
    text += (i == 0 ? "" : ", ") + names[i];
  }
  if (names.size() > kShownOutputs) {
    text += ", and " + std::to_string(names.size() - kShownOutputs) + " more";
  }
  return text + ".";
}

std::vector<std::string> SequentialEquivalenceResult::combinationalProofLines() const {
  if (outputsProvedCombinationally.empty()) {
    return {};
  }
  return {std::to_string(outputsProvedCombinationally.size()) + " of " +
              std::to_string(totalOutputs) +
              " outputs proved by comparing the logic between matching registers: " +
              listed(outputsProvedCombinationally),
          "Whatever one design can do after power-up, the other can do too. Two chips can "
          "still show different values until their registers are loaded."};
}

std::vector<std::string> SequentialEquivalenceResult::unknownOutputLines() const {
  std::vector<std::string> lines;
  if (!outputsNotCompared.empty()) {
    lines.push_back(std::to_string(outputsNotCompared.size()) + " of " +
                    std::to_string(totalOutputs) +
                    " outputs not proved: a register behind them has no known "
                    "value where the comparison starts, so a difference may hide "
                    "behind X: " +
                    listed(outputsNotCompared));
    lines.emplace_back(
        "Declare a reset that reaches their registers to compare them. An x "
        "literal or a net without a driver never gets a known value.");
  }
  if (outputsAtQueryLimit != 0) {
    lines.push_back("The search for a difference after the reset stopped at its limit of " +
                    std::to_string(searchQueryLimit) + " solver queries on " +
                    std::to_string(outputsAtQueryLimit) +
                    " of them. Raise the limit to search further "
                    "(sec_reset.search_query_limit, --sec-reset-search-query-limit).");
  }
  return lines;
}

std::string SequentialEquivalenceResult::fullReason() const {
  std::string text = reason;
  for (const auto& line : unknownOutputLines()) {
    text += (text.empty() ? "" : text.back() == '.' ? " " : ". ") + line;
  }
  return text;
}

namespace {

// `model` with the state bits of `start` alone, which start with its values.
SequentialDesignModel startedModel(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, bool, SignalKeyHash>& start) {
  SequentialDesignModel started = model;
  started.initialStateValueByKey = start;
  std::erase_if(started.stateBits, [&](const SignalKey& key) {
    if (start.contains(key)) {
      return false;
    }
    started.nextStateExprByStateKey.erase(key);
    started.inputVarByKey.erase(key);
    return true;
  });
  return started;
}

// The model that the comparison from `start` runs on.
SequentialDesignModel startedModel(const SequentialDesignModel& model, const StartState& start,
                                   size_t design) {
  SequentialDesignModel started = startedModel(model, start.state[design]);
  startAtAnyLevel(started, start.openLevels[design]);
  return started;
}

// `model` in the state that the declared reset ends in. A register without a
// known value there has no start value, so it is unknown in dual rail.
SequentialDesignModel resetModel(const SequentialDesignModel& model, const StartState& start,
                                 size_t design) {
  SequentialDesignModel started = model;
  started.initialStateValueByKey.clear();
  for (const auto& [key, value] : start.reached[design]) {
    if (value.has_value()) {
      started.initialStateValueByKey.emplace(key, *value);
    }
  }
  startAtAnyLevel(started, start.openLevels[design]);
  return started;
}

// `model` for a waveform: it starts at time 0, with every input at any level.
SequentialDesignModel shownModel(SequentialDesignModel model) {
  startAtAnyLevel(model, std::vector<SignalKey>(model.clockLevelInputs));
  return model;
}

// The inputs of a trace by step. An input that the trace does not name is
// free: 0.
using InputSteps = std::vector<std::vector<bool>>;

std::vector<KInductionResult::FrameInputAssignments> inputFrames(
    const InputSteps& steps, const std::vector<std::string>& names) {
  std::vector<KInductionResult::FrameInputAssignments> frames;
  for (const auto& values : steps) {
    auto& frame = frames.emplace_back();
    frame.frame = frames.size() - 1;
    for (size_t i = 0; i < names.size(); ++i) {
      frame.assignments.push_back({names[i], values[i]});
    }
  }
  return frames;
}

// The steps of the declared reset before the trace `witness`. An input whose
// value before the first compared step is open has the value it has in it.
InputSteps resetSteps(const StartState& start,
                      const KInductionResult::CounterexampleWitness& witness,
                      const SequentialDesignModel& model, const AlignedSignals& inputs) {
  std::unordered_set<std::string> open;
  for (const auto& key : start.openLevels[0]) {
    open.insert(model.displayNameByKey.at(key));
  }
  InputSteps steps = start.resetTrace;
  for (const auto& frame : witness.inputTrace) {
    for (const auto& assignment : frame.assignments) {
      if (frame.frame == 0 && open.contains(assignment.signal)) {
        const auto it = std::find(inputs.names.begin(), inputs.names.end(), assignment.signal);
        for (auto& step : steps) {
          step[it - inputs.names.begin()] = assignment.value;
        }
      }
    }
  }
  return steps;
}

// The trace `witness` of a proof that started after the steps `reset`, as a
// trace of the designs. An input that a clock pin reads is in the proof the
// value it changes to in a step (addInputLevels); here every step lists the
// values that its outputs were compared with.
KInductionResult::CounterexampleWitness designTrace(
    KInductionResult::CounterexampleWitness witness, const InputSteps& reset,
    const SequentialDesignModel& model, const AlignedSignals& inputs) {
  std::unordered_map<std::string, size_t> position;
  for (size_t i = 0; i < inputs.names.size(); ++i) {
    position.emplace(inputs.names[i], i);
  }
  InputSteps steps = reset;
  steps.resize(reset.size() + witness.badFrame + 1, std::vector<bool>(inputs.names.size()));
  for (const auto& frame : witness.inputTrace) {
    if (frame.frame > witness.badFrame) {
      continue;
    }
    for (const auto& assignment : frame.assignments) {
      if (const auto it = position.find(assignment.signal); it != position.end()) {
        steps[reset.size() + frame.frame][it->second] = assignment.value;
      }
    }
  }
  const std::unordered_set<SignalKey, SignalKeyHash> levels(model.clockLevelInputs.begin(),
                                                            model.clockLevelInputs.end());
  for (size_t i = 0; i < inputs.keys0.size(); ++i) {
    if (levels.contains(inputs.keys0[i])) {
      // At time 0 the value before the step is the value itself.
      for (size_t step = steps.size() - 1; step > 0; --step) {
        steps[step][i] = steps[step - 1][i];
      }
    }
  }
  const auto middle = steps.begin() + static_cast<std::ptrdiff_t>(reset.size());
  witness.resetInputTrace = inputFrames({steps.begin(), middle}, inputs.names);
  witness.inputTrace = inputFrames({middle, steps.end()}, inputs.names);
  return witness;
}

// Compares the outputs of `model` only where the input `clock` rises. A property p on
// a clock, p@clk, has to hold where clk ticks: Ganai and Gupta, "Efficient BMC for
// Multi-Clock Systems with Clocked Specifications", ASP-DAC 2007, section II.A, rule
// R1. Here p says that the two designs give the same value, and the value is the one
// from before the step in which the clock rises, as an assertion on this clock samples
// it (IEEE 1800-2017, 16.5.1) and a register on it loads it (ClockLevels.h). In every
// other step the outputs are 0 in both designs.
void compareWhereClockRises(SequentialDesignModel& model, const SignalKey& clock) {
  const SignalKey level = SequentialDesignModel::clockLevelStateKey(clock);
  BoolExpr* const rises =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(model.inputVarByKey.at(level))),
                    BoolExpr::Var(model.inputVarByKey.at(clock)));
  for (auto& [_, output] : model.observedOutputExprByKey) {
    output = BoolExpr::And(rises, output);
  }
}

// Adds the proof of the compared outputs to `result`. Every output is a circuit
// of its own, so the proved ones count without the others (Khasidashvili and
// Hanna, "SAT-based methods for sequential hardware equivalence verification
// without synchronization", ENTCS 89(4), 2003, section 2).
void addProof(SequentialEquivalenceResult& result, SequentialEquivalenceResult part,
              const std::vector<size_t>& outputs, const std::vector<std::string>& names) {
  std::unordered_map<std::string, size_t> position;
  for (const size_t output : outputs) {
    position.emplace(names[output], output);
  }
  const auto append = [](std::vector<std::string>& to, const std::vector<std::string>& from) {
    to.insert(to.end(), from.begin(), from.end());
  };
  append(result.skippedObservedOutputs, part.skippedObservedOutputs);
  append(result.multiClockDomainSkippedOutputs, part.multiClockDomainSkippedOutputs);
  append(result.opaqueCellSkippedOutputs, part.opaqueCellSkippedOutputs);
  const size_t provedBefore = result.outputsProvedCombinationally.size();
  const size_t proved = provedBefore + provedOutputCount(part);
  part.coveredOutputs += provedBefore;
  if (proved != part.coveredOutputs) {
    auto& progress = result.proofProgress.emplace();
    progress.provenOutputs = proved;
    progress.totalOutputs = part.coveredOutputs;
    if (part.proofProgress.has_value()) {
      progress.engineLabel = part.proofProgress->engineLabel;
      for (auto& output : part.proofProgress->unprovenOutputs) {
        const auto it = position.find(output.name);
        progress.unprovenOutputs.push_back(
            {it == position.end() ? output.index : it->second, std::move(output.name)});
      }
    }
  }
  result.coveredOutputs = part.coveredOutputs;
  result.bound = part.bound;
  result.reachedMaxK = part.reachedMaxK;
  result.searchedSteps = part.searchedSteps;
  result.reason = std::move(part.reason);
  if (proved != 0) {
    result.status = proved == result.totalOutputs ? SequentialEquivalenceStatus::Equivalent
                                                  : SequentialEquivalenceStatus::PartiallyProved;
  }
}

}  // namespace

// The outputs whose logic is equal between matching registers are proved first,
// for every state of the registers (CombinationalCheck.h), and the sequential
// check is for the others alone, in this order as in Moon, Bjesse and Pixley, "A
// Compositional Approach to the Combination of Combinational and Sequential
// Equivalence Checking of Circuits Without Known Reset States", DATE 2007, section
// 6.
// For the others the comparison starts in the state that the declared start
// values, or the declared reset, give (StartState.h). An output that an input
// sequence can make unknown from there is not compared, and not proved. The
// others are proved equal in every step from that state, with all inputs free,
// clocks and resets as well. A difference is a difference of the designs.
SequentialEquivalenceResult SequentialEquivalenceStrategy::runExtractedModels(
    const SequentialDesignModel& extracted0,
    const SequentialDesignModel& extracted1,
    size_t maxK) const {
  const bool secDiagEnabled = std::getenv("KEPLER_SEC_DIAG") != nullptr;
  logSecDiagLine(secDiagEnabled, "SEC diag: start run from extracted models");

  // Compact SEC can release the elaborated Naja DBs after extraction and run
  // entirely from these value-type models. Rebuilding the boundary summaries
  // here keeps normal and compact flows reporting the same coverage details.
  std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports;
  const auto unsupported = [&](std::string reason, const OutputCoverageSelection& coverage) {
    return makeSecResult(SequentialEquivalenceStatus::Unsupported, 0, std::move(reason), coverage,
                         extractedBoundaryReports);
  };
  for (const auto& [model, design] :
       {std::pair{&extracted0, "design0"}, {&extracted1, "design1"}}) {
    appendExtractedBoundaryReports(*model, design, extractedBoundaryReports);
    if (model->hasUnsupportedFeatures()) {
      return unsupported(joinReasons(model->unsupportedReasons), {});
    }
  }

  // Both designs read one set of inputs, so an input whose change one of them
  // sees changes for both.
  SequentialDesignModel model0 = extracted0;
  SequentialDesignModel model1 = extracted1;
  auto levels = inputsReadAfterStep(model0);
  const auto levels1 = inputsReadAfterStep(model1);
  levels.insert(levels.end(), levels1.begin(), levels1.end());
  addInputLevels(model0, levels);
  addInputLevels(model1, levels);

  // Align the externally visible interface, and leave out the outputs whose
  // logic the extraction could not model. Internal names are candidate hints
  // only; relations are certified below.
  const AlignedSecInterface aligned = alignSecInterface(model0, model1, secDiagEnabled);
  if (aligned.outputs.names.empty()) {
    return unsupported(
        "No aligned observed outputs remain after skipping unverifiable cones, "
        "including opaque internal cells and connectivity failures.",
        aligned.outputCoverage);
  }
  StartStateRequest request;
  request.models = {&model0, &model1};
  for (size_t i = 0; i < aligned.inputs.names.size(); ++i) {
    request.inputs.push_back({aligned.inputs.keys0[i], aligned.inputs.keys1[i]});
  }
  for (size_t i = 0; i < aligned.outputs.names.size(); ++i) {
    request.outputs.push_back({aligned.outputs.keys0[i], aligned.outputs.keys1[i]});
  }
  if (auto error = resolveResetInputs(resetSpec_, aligned.inputs, request.resetInputs,
                                      request.resetClocks)) {
    return unsupported(*error, aligned.outputCoverage);
  }
  const auto noClock = [&](const std::string& name) {
    std::string found;
    for (const size_t clock : clocksOf(request)) {
      found += (found.empty() ? " Clocks found: " : ", ") + aligned.inputs.names[clock];
    }
    return name + "` is not a clock of either design." + found + (found.empty() ? "" : ".");
  };
  if (const auto wrong = namedNoClocks(request); !wrong.empty()) {
    const auto position = std::find(request.resetClocks.begin(), request.resetClocks.end(),
                                    wrong.front()) -
                          request.resetClocks.begin();
    return unsupported("reset clock `" + noClock(resetSpec_.clocks[position]) +
                           " To hold an input at a fixed value during the reset, list it "
                           "under the reset ports.",
                       aligned.outputCoverage);
  }
  // The outputs in every step, for the report of a difference.
  std::array<decltype(model0.observedOutputExprByKey), 2> shownOutputs;
  if (!comparedClock_.empty()) {
    size_t position = 0;
    if (resolveResetPort(comparedClock_, aligned.inputs, position).has_value()) {
      return unsupported("The clock to compare at, `" + comparedClock_ +
                             "`, is not the name of one top-level input of both designs.",
                         aligned.outputCoverage);
    }
    StartStateRequest named;
    named.models = request.models;
    named.inputs = request.inputs;
    named.resetClocks = {position};
    if (!namedNoClocks(named).empty() ||
        !model0.inputVarByKey.contains(
            SequentialDesignModel::clockLevelStateKey(aligned.inputs.keys0[position]))) {
      return unsupported("The clock to compare at, `" + noClock(comparedClock_),
                         aligned.outputCoverage);
    }
    shownOutputs = {model0.observedOutputExprByKey, model1.observedOutputExprByKey};
    compareWhereClockRises(model0, aligned.inputs.keys0[position]);
    compareWhereClockRises(model1, aligned.inputs.keys1[position]);
  }
  request.resetCycles = resetSpec_.cycles;
  // Each design with its inputs at any level at the start, for the outputs that
  // a model checker has to clear.
  std::array<std::optional<SequentialDesignModel>, 2> atAnyLevel;
  // The solver queries that the check of one output may take in a design.
  constexpr size_t kUnknownQueries = 20000;
  request.staysKnown = [&](const StartState& reached, size_t output) {
    for (size_t d = 0; d < 2; ++d) {
      auto& model = atAnyLevel[d];
      if (!model.has_value()) {
        model = *request.models[d];
        startAtAnyLevel(*model, reached.openLevels[d]);
      }
      auto start = reached.reached[d];
      start.emplace(SequentialDesignModel::begunStateKey(), false);
      const UnknownOutputCheck check =
          unknownOutputCheck(*model, start, request.outputs[output][d]);
      SequentialEquivalenceStrategy strategy(nullptr, nullptr, solverType_, SecEngine::Pdr,
                                             SecEncoding::Binary);
      InternalRelationOptions options;
      options.learnInternalRelations = false;
      options.binaryRelationRound = false;
      strategy.setInternalRelationOptions(options);
      strategy.setPdrQueryLimit(kUnknownQueries);
      // Only the verdict is used.
      strategy.setPdrTrace(false);
      const auto verdict =
          strategy.compareFromInitialStates(check.candidate, check.reference, maxK);
      if (verdict.status != SequentialEquivalenceStatus::Equivalent) {
        return false;
      }
    }
    return true;
  };
  // First the outputs that are equal whatever the registers hold. An export holds
  // the whole problem, so it leaves none out.
  CombinationalCheck combinational;
  if (!exportOptions_.enabled()) {
    combinational = checkCombinationally(request, solverType_);
    request.proved = combinational.proved;
    if (secDiagEnabled || secSummaryStatsEnabled()) {
      printf("SEC summary: combinational_check registers=%zu/%zu pairs=%zu proved_outputs=%zu/%zu\n",
             combinational.registers[0], combinational.registers[1], combinational.pairs,
             static_cast<size_t>(std::count(request.proved.begin(), request.proved.end(), true)),
             request.proved.size());
      fflush(stdout);
    }
  }
  const StartState start = findStartState(request);

  SequentialEquivalenceResult result = makeSecResult(
      SequentialEquivalenceStatus::Inconclusive, 0, "", aligned.outputCoverage,
      extractedBoundaryReports);
  for (size_t output = 0; output < combinational.proved.size(); ++output) {
    if (combinational.proved[output]) {
      result.outputsProvedCombinationally.push_back(aligned.outputs.names[output]);
    }
  }
  result.coveredOutputs = result.outputsProvedCombinationally.size();
  if (result.coveredOutputs != 0) {
    result.status = result.coveredOutputs == result.totalOutputs
                        ? SequentialEquivalenceStatus::Equivalent
                        : SequentialEquivalenceStatus::PartiallyProved;
  }
  result.resetReport = resetReport(model0, model1, start,
                                   request.resetInputs.empty() ? 0 : request.resetCycles);
  for (const size_t clock : start.runningClocks) {
    result.resetReport.runningClocks.push_back(aligned.inputs.names[clock]);
  }
  for (const size_t clock : start.clocks) {
    result.resetReport.clocks.push_back(aligned.inputs.names[clock]);
  }
  for (const size_t output : start.notCompared) {
    const std::string& name = aligned.outputs.names[output];
    result.outputsNotCompared.push_back(name);
    result.skippedObservedOutputs.push_back(
        name + ": a register behind it has no known value where the comparison starts");
  }
  SequentialEquivalenceResult part;
  if (!start.compared.empty()) {
    SequentialEquivalenceStrategy stage(*this);
    for (const size_t output : start.compared) {
      stage.comparedOutputs_.insert(aligned.outputs.names[output]);
    }
    part = stage.compareFromInitialStates(
        startedModel(model0, start, 0), startedModel(model1, start, 1), maxK);
  }
  // An output that is not compared can still show a difference: a step in which
  // one design gives 0 and the other 1, with every register that the declared
  // reset leaves unknown still unknown. The reset and the trace are then one
  // input sequence from the unknown state that separates every pair of start
  // states (Khasidashvili and Hanna, ENTCS 89(4), 2003, definition 6.1 and
  // section 6.2). A search that finds none, or uses up its queries, says nothing
  // about the output.
  if (part.status != SequentialEquivalenceStatus::Different &&
      part.status != SequentialEquivalenceStatus::Exported && !exportOptions_.dumpOnly &&
      !request.resetInputs.empty() && !start.notCompared.empty()) {
    SequentialEquivalenceStrategy search(*this);
    search.secEngine_ = SecEngine::Pdr;
    search.encoding_ = SecEncoding::DualRailSteady;
    search.exportOptions_ = {};
    search.setPdrQueryLimit(resetSpec_.searchQueryLimit);
    // Registers that are equal on both rails shorten the search. The relations
    // that hold for 0 and 1 alone are left out.
    search.internalRelationOptions_.binaryRelationRound = false;
    search.internalRelationOptions_.signalCorrespondence = false;
    search.internalRelationOptions_.compatibleRegisterGuesses = false;
    for (const size_t output : start.notCompared) {
      search.comparedOutputs_.insert(aligned.outputs.names[output]);
    }
    SequentialEquivalenceResult found = search.compareFromInitialStates(
        resetModel(model0, start, 0), resetModel(model1, start, 1), maxK);
    if (found.status == SequentialEquivalenceStatus::Different) {
      part = std::move(found);
      part.coveredOutputs = start.compared.size();
    } else {
      result.outputsAtQueryLimit = found.outputsAtQueryLimit;
      result.searchQueryLimit = resetSpec_.searchQueryLimit;
    }
  }
  if (part.status == SequentialEquivalenceStatus::Different) {
    if (part.witness.has_value()) {
      KInductionResult::CounterexampleWitness proofTrace = *part.witness;
      const InputSteps reset = resetSteps(start, proofTrace, model0, aligned.inputs);
      part.witness = designTrace(std::move(*part.witness), reset, model0, aligned.inputs);
      if (!comparedClock_.empty()) {
        model0.observedOutputExprByKey = shownOutputs[0];
        model1.observedOutputExprByKey = shownOutputs[1];
      }
      part.reason = formatCounterexampleWitness(
          {KInductionStatus::Different, part.bound, part.witness}, model0, model1, top0_, top1_);
      if (waveform_) {
        proofTrace.resetInputTrace = inputFrames(reset, aligned.inputs.names);
        const SequentialDesignModel shown0 = shownModel(model0);
        const SequentialDesignModel shown1 = shownModel(model1);
        ComparisonWaveformRequest waveform;
        waveform.designs = {{{&shown0, top0_}, {&shown1, top1_}}};
        waveform.comparedOutputs = aligned.outputs.names;
        part.waveform = buildComparisonVcd(waveform, proofTrace, &part.testbench);
      }
    }
    part.totalOutputs = result.totalOutputs;
    part.coveredOutputs += result.coveredOutputs;
    part.outputsProvedCombinationally = std::move(result.outputsProvedCombinationally);
    part.resetReport = result.resetReport;
    return part;
  }
  if (start.compared.empty()) {
    return result;
  }
  if (part.status == SequentialEquivalenceStatus::Exported) {
    result.reason = part.reason;
    result.status = part.status;
    result.coveredOutputs = part.coveredOutputs;
    return result;
  }
  addProof(result, std::move(part), start.compared, aligned.outputs.names);
  return result;
}

SequentialEquivalenceResult SequentialEquivalenceStrategy::compareFromInitialStates(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    size_t maxK) const {
  const bool secDiagEnabled = std::getenv("KEPLER_SEC_DIAG") != nullptr;
  // A clock cycle is a step in which the clock rises and one in which it falls.
  // The bounds count cycles.
  const size_t stepsPerCycle = model0.clockLevelInputs.empty() ? 1 : 2;
  maxK *= stepsPerCycle;
  const std::vector<ExtractedBoundaryReportEntry> extractedBoundaryReports;
  AlignedSecInterface aligned = alignSecInterface(model0, model1, secDiagEnabled);
  if (!comparedOutputs_.empty()) {
    keepOutputs(aligned, comparedOutputs_);
  }
  if (aligned.outputs.names.empty()) {
    return makeSecResult(
        SequentialEquivalenceStatus::Unsupported,
        0,
        "No aligned observed outputs remain after skipping unverifiable cones, "
        "including opaque internal cells and connectivity failures.",
        aligned.outputCoverage,
        extractedBoundaryReports);
  }

  if (secDiagEnabled) {
    printf(
        "SEC diag: aligned_inputs=%zu aligned_outputs=%zu "
        "state_bits0=%zu state_bits1=%zu\n",
        aligned.inputs.names.size(),
        aligned.outputs.names.size(),
        model0.stateBits.size(),
        model1.stateBits.size());
    fflush(stdout);
  }

  // Phase 3: rewrite both designs into one shared symbol space and preserve the
  // exact extracted initial predicate as IC3/PDR's F[0].
  SharedSecSymbolSpace symbolSpace = buildSharedSecSymbolSpace(
      model0, model1, aligned.inputs, aligned.outputs);
  integrateInitialState(
      model0,
      model1,
      symbolSpace.state0Symbols,
      symbolSpace.state1Symbols,
      symbolSpace.problem);
  symbolSpace.problem.observedOutputNames = aligned.outputs.names;
  // KI and PDR both work on small COI slices of a potentially huge SEC
  // problem. Keep next-state formulas in their extracted-model symbol space
  // until the proof engine actually asks for a transition; otherwise PDR
  // materializes the full ASIC transition relation before output batching can
  // use it. Output remapping happens after the startup coverage filter so
  // skipped top outputs never allocate SAT symbols or proof obligations.
  // IMC reads every transition directly; it gets the lazy store only for the
  // binary relation passes, which read the 0/1 functions through it, and its
  // transitions are materialized once those passes are done.
  const bool useLazyTransitionRemapping =
      secEngine_ == SecEngine::KInduction || secEngine_ == SecEngine::Pdr ||
      secEngine_ == SecEngine::Bmc ||
      (secEngine_ == SecEngine::Imc && encoding_ == SecEncoding::DualRailSteady);
  KInductionProblem proofProblem;
  if (encoding_ == SecEncoding::DualRailSteady) {
    proofProblem = buildDualRailSecProblem(
        model0,
        model1,
        aligned.inputs,
        aligned.outputs,
        symbolSpace,
        useLazyTransitionRemapping,
        secDiagEnabled);
  } else {
    const auto remapped = remapSecExpressions(
        model0,
        model1,
        aligned.outputs,
        symbolSpace,
        symbolSpace.problem,
        !useLazyTransitionRemapping,
        secDiagEnabled);
    if (useLazyTransitionRemapping) {
      attachLazyTransitions(
          model0,
          model1,
          symbolSpace.state0Symbols,
          symbolSpace.state1Symbols,
          std::move(symbolSpace.localToCombined0),
          std::move(symbolSpace.localToCombined1),
          symbolSpace.problem);
    }
    buildSecPropertiesAndTransitions(
        model0,
        model1,
        aligned.outputs,
        symbolSpace.state0Symbols,
        symbolSpace.state1Symbols,
        remapped,
        symbolSpace.problem,
        secDiagEnabled);
    proofProblem = symbolSpace.problem;
  }
  noteMemorySymbols(model0, proofProblem.state0Symbols, proofProblem);
  noteMemorySymbols(model1, proofProblem.state1Symbols, proofProblem);
  InternalRelationOptions relationOptions = internalRelationOptions_;
  relationOptions.signalCorrespondenceStep *= stepsPerCycle;
  learnInternalStateRelations(model0, model1, proofProblem,
      relationOptions, solverType_, secDiagEnabled || secSummaryStatsEnabled());
  // An output the passes proved carries a true obligation. On a large design
  // the interpolation engine proves each output by itself, so when none is
  // left it has nothing to prove: equivalent signals have proved the designs
  // equal without a state-space traversal (van Eijk, TCAD 2000), and the
  // transitions of such a design are costly to build.
  const auto& closedOutputs = proofProblem.structurallyProvedOutputs;
  const bool provedByPasses =
      secEngine_ == SecEngine::Imc && proofProblem.lazyTransitions != nullptr &&
      proofProblem.usesLargeDualRailImc() &&
      closedOutputs.size() == proofProblem.observedOutputExprs0.size() &&
      std::find(closedOutputs.begin(), closedOutputs.end(), false) ==
          closedOutputs.end();
  if (secEngine_ == SecEngine::Imc && !provedByPasses) {
    materializeLazyTransitions(proofProblem);
  }
  if (internalRelationOptions_.learnInternalRelations) {
    mergeProvedStateRelations(proofProblem, secDiagEnabled);
  }

  if (exportOptions_.enabled()) {
    exportSecBtor2File(proofProblem, exportOptions_.path,
        {aligned.outputCoverage.totalOutputs, aligned.outputCoverage.skippedOutputs});
    if (exportOptions_.dumpOnly) {
      return makeSecResult(SequentialEquivalenceStatus::Exported, 0,
          "BTOR2 exported to " + exportOptions_.path + "; proof not run",
          aligned.outputCoverage, extractedBoundaryReports);
    }
  }

  // Phase 4: hand the fully normalized SEC transition system to the requested
  // top-level engine. From here on, every engine sees the same problem and only
  // differs in how it searches for proofs or counterexamples.
  if (secDiagEnabled) {
    fprintf(stderr, "SEC diag: entering %s\n", describeSecEngine(secEngine_));
    fflush(stderr);
  }

  const auto completeResult = [&](SequentialEquivalenceResult result) {
    if (completeCounterexample_ &&
        result.status == SequentialEquivalenceStatus::Different) {
      auto witness = findFullCounterexampleWitness(proofProblem, solverType_,
                                                   result.bound);
      if (!witness)
        throw std::runtime_error(
            "Cannot reconstruct full counterexample report witness");
      result.bound = witness->badFrame;
      result.witness = std::move(witness);
    }
    return result;
  };

  if (provedByPasses) {
    return completeResult(finishDualRailImcProof(
        proofProblem, {IMCStatus::Equivalent, 0}, aligned.outputCoverage,
        extractedBoundaryReports));
  }
  return completeResult(runSelectedSecEngine(
      secEngine_,
      proofProblem,
      maxK,
      solverType_,
      model0,
      model1,
      top0_,
      top1_,
      aligned.outputCoverage,
      extractedBoundaryReports,
      pdrQueryLimit_,
      pdrTrace_));
}

}  // namespace KEPLER_FORMAL::SEC
