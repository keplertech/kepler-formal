// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "BoolExprCache.h"
#include "DNL.h"
#include "NLDB0.h"
#include "NLName.h"
#include "NLUniverse.h"
#include "SNLDesign.h"
#include "SNLDesignModeling.h"
#include "SNLLibertyConstructor.h"
#include "SNLSVConstructor.h"
#include "SNLPath.h"
#include "SNLBusNet.h"
#include "SNLBusNetBit.h"
#include "SNLBusTerm.h"
#include "SNLBusTermBit.h"
#include "SNLInstance.h"
#include "SNLInstParameter.h"
#include "SNLParameter.h"
#include "SNLScalarNet.h"
#include "SNLScalarTerm.h"
#include "common/AlignedSignals.h"
#include "common/BoolExprUtils.h"
#include "common/ProofProblemDebug.h"
#include "common/SecDiag.h"
#include "imc/CraigInterpolatingModelChecker.h"
#include "imc/ExactInterpolantSynthesizer.h"
#include "imc/IMCEngine.h"
#include "kinduction/KInductionEngine.h"
#include "kinduction/OutputBatching.h"
#include "pdr/PDREngine.h"
#include "kinduction/BaseCaseSolver.h"
#include "kinduction/SatEncoding.h"
#include "kinduction/InductionStepSolver.h"
#include "model/SecNetlistChecks.h"
#include "model/SequentialDesignModel.h"
#include "model/StatefulCellDecomposition.h"
#include "property/PropertyWaveform.h"
#include "proof/TransitionExprResolver.h"
#include "BuildPrimaryOutputClauses.h"
#include "Tree2BoolExpr.h"
#include "clocks/SecClockModel.h"
#include "strategy/SequentialEquivalenceStrategy.h"

using namespace naja::NL;
using namespace KEPLER_FORMAL::SEC;
using KEPLER_FORMAL::BoolExpr;

namespace KEPLER_FORMAL::SEC::detail {

namespace {

struct PendingPinTermForTest {
  naja::DNL::DNLID termID = naja::DNL::DNLID_MAX;
  naja::NL::NLID::Bit bit = 0;
};

struct PendingTransitionForTest {
  naja::DNL::DNLID stateTermID = naja::DNL::DNLID_MAX;
  naja::NL::NLID::Bit stateBit = 0;
  size_t independentStateOutputCount = 0;
  std::unordered_map<std::string, std::vector<PendingPinTermForTest>> pinTermIDs;
};

size_t countTextOccurrences(
    const std::string& text,
    const std::string& needle) {
  size_t count = 0;
  size_t pos = 0;
  while ((pos = text.find(needle, pos)) != std::string::npos) {
    ++count;
    pos += needle.size();
  }
  return count;
}

struct ConeTraceForTest {
  std::vector<std::vector<std::string>> levels;
  std::set<std::string> allTerms;
};

struct ConeDiffReportForTest {
  ConeTraceForTest trace;
  std::string error;
};

struct ScopedDnlContextForTest {
  explicit ScopedDnlContextForTest(naja::NL::SNLDesign* top)
      : universe_(naja::NL::NLUniverse::get()),
        previousTop_(universe_ ? universe_->getTopDesign() : nullptr) {
    if (universe_ == nullptr) {
      throw std::runtime_error("NLUniverse not created for SEC cone tracing");
    }

    naja::DNL::destroy();
    universe_->setTopDesign(top);
    dnl_ = naja::DNL::get();
  }

  ~ScopedDnlContextForTest() {
    naja::DNL::destroy();
    if (universe_ != nullptr && previousTop_ != nullptr) {
      universe_->setTopDesign(previousTop_);
    }
  }

  naja::DNL::DNLFull* dnl() const {
    return dnl_;
  }

 private:
  naja::NL::NLUniverse* universe_ = nullptr;
  naja::NL::SNLDesign* previousTop_ = nullptr;
  naja::DNL::DNLFull* dnl_ = nullptr;
};

std::string formatBoolValueForTest(bool value) {
  return value ? "1" : "0";
}


std::optional<naja::DNL::DNLID> resolvePendingPinTermIDForTest(
    const PendingTransitionForTest& pending,
    const char* pinName) {
  const auto pinIt = pending.pinTermIDs.find(pinName);
  if (pinIt == pending.pinTermIDs.end()) {
    return std::nullopt;
  }

  const auto& candidates = pinIt->second;
  if (candidates.empty()) {
    return std::nullopt;
  }

  if (candidates.size() > 1) {
    for (const auto& candidate : candidates) {
      if (candidate.bit == pending.stateBit) {
        return candidate.termID;
      }
    }
    throw std::runtime_error(
        "Missing bit-matched sequential pin `" + std::string(pinName) + "`");
  }

  const bool isDataPin = std::string(pinName) == "D";
  if (isDataPin && pending.independentStateOutputCount > 1) {
    throw std::runtime_error(
        "Shared scalar D input cannot define multiple independent state outputs");
  }

  return candidates.front().termID;
}

BoolExpr* getRequiredOutputExprForTest(
    const PendingTransitionForTest& pending,
    const char* pinName,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  const auto resolvedTermID = resolvePendingPinTermIDForTest(pending, pinName);
  if (!resolvedTermID.has_value()) {
    return nullptr;
  }
  const auto exprIt = outputExprByTerm.find(*resolvedTermID);
  if (exprIt == outputExprByTerm.end()) {
    throw std::runtime_error(
        "Missing combinational expression for sequential pin `" +
        std::string(pinName) + "`");
  }
  return exprIt->second;
}

std::vector<std::string> setDifferenceForTest(const std::set<std::string>& lhs,
                                              const std::set<std::string>& rhs) {
  std::vector<std::string> diff;
  std::set_difference(
      lhs.begin(), lhs.end(), rhs.begin(), rhs.end(), std::back_inserter(diff));
  return diff;
}

std::string describeMismatchedNamesForTest(const std::vector<std::string>& lhs,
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

std::map<SignalKey, std::string, SignalKeyLess> buildKeyToNameMapForTest(
    const std::vector<SignalKey>& keys,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames,
    const char* label) {
  std::map<SignalKey, std::string, SignalKeyLess> byKey;
  for (const auto& key : keys) {
    const auto nameIt = displayNames.find(key);
    if (nameIt == displayNames.end()) {
      throw std::runtime_error(
          std::string("Missing display name for SEC ") + label);
    }
    const auto [_, inserted] = byKey.emplace(key, nameIt->second);
    if (!inserted) {
      throw std::runtime_error(
          std::string("Duplicate SEC ") + label + " key `" +
          signalKeyToString(key) + "`");
    }
  }
  return byKey;
}

std::vector<std::string> sortedNamesForTest(
    const std::map<SignalKey, std::string, SignalKeyLess>& byKey) {
  std::vector<std::string> names;
  names.reserve(byKey.size());
  for (const auto& [_, name] : byKey) {
    names.push_back(name);
  }
  return names;
}

std::optional<naja::DNL::DNLID> findTermByDisplayNameForTest(
    naja::DNL::DNLFull* dnl,
    const std::string& signalName);

std::string getTerminalDisplayNameForTest(
    const naja::DNL::DNLTerminalFull& terminal);

std::vector<naja::DNL::DNLID> resolveTermsByKeyForTest(
    naja::DNL::DNLFull* dnl,
    const std::vector<SignalKey>& keys);

std::string formatConeTermForTest(naja::DNL::DNLFull* dnl,
                                  naja::DNL::DNLID termID);

ConeTraceForTest buildConeTraceForTest(
    naja::DNL::DNLFull* dnl,
    naja::DNL::DNLID seedTermID,
    const std::vector<naja::DNL::DNLID>& environmentInputs);

std::string formatConeTracebackForTest(
    const KInductionResult::CounterexampleWitness& witness,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1);

}  // namespace

BoolExpr* buildNextStateExprForTest(
    size_t stateTermID,
    const std::unordered_map<std::string, naja::DNL::DNLID>& pinTermIDs,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  PendingTransitionForTest pending;
  pending.stateTermID = stateTermID;
  pending.independentStateOutputCount = 1;
  for (const auto& [pinName, termID] : pinTermIDs) {
    pending.pinTermIDs[pinName].push_back({termID, 0});
  }

  if (pending.stateTermID >= termDNLID2varID.size()) {
    throw std::runtime_error("Sequential state term is out of range");
  }

  const size_t stateVarID = termDNLID2varID[pending.stateTermID];
  if (stateVarID < 2) {
    throw std::runtime_error("Sequential state bit was mapped to a constant");
  }

  BoolExpr* data = getRequiredOutputExprForTest(pending, "D", outputExprByTerm);
  if (data == nullptr) {
    throw std::runtime_error("Unsupported sequential primitive without D input");
  }

  BoolExpr* current = BoolExpr::Var(stateVarID);
  BoolExpr* next = data;

  if (BoolExpr* enable = getRequiredOutputExprForTest(pending, "E", outputExprByTerm)) {
    next = BoolExpr::Or(
        BoolExpr::And(enable, data),
        BoolExpr::And(BoolExpr::Not(enable), current));
  }

  BoolExpr* resetHigh =
      getRequiredOutputExprForTest(pending, "R", outputExprByTerm);
  BoolExpr* resetLow =
      getRequiredOutputExprForTest(pending, "RN", outputExprByTerm);
  BoolExpr* setHigh =
      getRequiredOutputExprForTest(pending, "S", outputExprByTerm);
  BoolExpr* setLow =
      getRequiredOutputExprForTest(pending, "SN", outputExprByTerm);

  auto applyForcedValue = [&](BoolExpr* asserted, bool value) {
    return BoolExpr::Or(
        BoolExpr::And(asserted,
                      value ? BoolExpr::createTrue() : BoolExpr::createFalse()),
        BoolExpr::And(BoolExpr::Not(asserted), next));
  };

  // Match production ordering: set/clear controls override reset/preset when
  // both are asserted, which keeps ASAP7 reset+set flops modeled in SEC.
  if (resetHigh) {
    next = applyForcedValue(resetHigh, false);
  }
  if (resetLow) {
    next = applyForcedValue(BoolExpr::Not(resetLow), false);
  }
  if (setHigh) {
    next = applyForcedValue(setHigh, true);
  }
  if (setLow) {
    next = applyForcedValue(BoolExpr::Not(setLow), true);
  }

  return next;
}

std::string formatStringListForTest(const std::vector<std::string>& values,
                                    size_t limit) {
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
  if (values.size() > printed) {
    oss << ", ... +" << (values.size() - printed) << " more";
  }
  return oss.str();
}

std::string formatConeLevelsForTest(
    const std::vector<std::vector<std::string>>& levels) {
  constexpr size_t kMaxLevels = 12;
  constexpr size_t kMaxTermsPerLevel = 12;

  if (levels.empty()) {
    return "    <no traced cone terms>\n";
  }

  std::ostringstream oss;
  const size_t printedLevels = std::min(levels.size(), kMaxLevels);
  for (size_t level = 0; level < printedLevels; ++level) {
    oss << "    step " << level << ": "
        << formatStringListForTest(levels[level], kMaxTermsPerLevel) << "\n";
  }
  if (levels.size() > printedLevels) {
    oss << "    ... +" << (levels.size() - printedLevels)
        << " more trace steps\n";
  }
  return oss.str();
}

std::string formatCounterexampleWitnessForTest(
    const KInductionResult& result,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1) {
  if (!result.witness.has_value()) {
    return "";
  }

  const auto& witness = *result.witness;
  std::ostringstream oss;
  oss << "Counterexample reaches the first bad frame at cycle "
      << witness.badFrame << ".\n";

  if (witness.inputTrace.empty()) {
    oss << "Input trace: <none>\n";
  } else {
    oss << "Input trace:\n";
    for (const auto& frame : witness.inputTrace) {
      oss << "  cycle " << frame.frame << ": ";
      if (frame.assignments.empty()) {
        oss << "<no environment inputs>";
      } else {
        for (size_t i = 0; i < frame.assignments.size(); ++i) {
          if (i) {
            oss << ", ";
          }
          oss << frame.assignments[i].signal << "="
              << formatBoolValueForTest(frame.assignments[i].value);
        }
      }
      oss << "\n";
    }
  }

  if (!witness.outputMismatches.empty()) {
    oss << "Observed output mismatches at cycle " << witness.badFrame << ":\n";
    for (const auto& mismatch : witness.outputMismatches) {
      oss << "  " << mismatch.signal << ": design0="
          << formatBoolValueForTest(mismatch.design0Value)
          << ", design1=" << formatBoolValueForTest(mismatch.design1Value) << "\n";
    }
  }

  oss << formatConeTracebackForTest(witness, model0, model1, top0, top1);
  return oss.str();
}

AlignedSignals alignSignalsByNameForTest(
    const std::vector<SignalKey>& keys0,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames0,
    const std::vector<SignalKey>& keys1,
    const std::unordered_map<SignalKey, std::string, SignalKeyHash>& displayNames1,
    const char* label) {
  const auto byKey0 = buildKeyToNameMapForTest(keys0, displayNames0, label);
  const auto byKey1 = buildKeyToNameMapForTest(keys1, displayNames1, label);
  if (byKey0.size() != byKey1.size()) {
    throw std::runtime_error(describeMismatchedNamesForTest(
        sortedNamesForTest(byKey0), sortedNamesForTest(byKey1), label));
  }

  auto it0 = byKey0.begin();
  auto it1 = byKey1.begin();
  for (; it0 != byKey0.end() && it1 != byKey1.end(); ++it0, ++it1) {
    if (it0->first != it1->first) {
      throw std::runtime_error(describeMismatchedNamesForTest(
          sortedNamesForTest(byKey0), sortedNamesForTest(byKey1), label));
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

SignalKey getTerminalPathKeyForTest(
    const naja::DNL::DNLTerminalFull& terminal) {
  SignalKey key;
  const auto pathNames = terminal.getDNLInstance().getPath().getPathNames();
  key.first.reserve(pathNames.size() + 1);
  for (const auto& name : pathNames) {
    key.first.push_back(name.getID());
  }
  key.first.push_back(terminal.getSnlBitTerm()->getName().getID());
  key.second.push_back(
      static_cast<naja::NL::NLID::DesignObjectID>(terminal.getSnlBitTerm()->getBit()));
  return key;
}

std::optional<naja::DNL::DNLID> findTermByKeyForTest(
    naja::DNL::DNLFull* dnl,
    const SignalKey& key) {
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;
    }
    if (getTerminalPathKeyForTest(term) == key) {
      return termID;
    }
  }
  return std::nullopt;
}

std::vector<naja::DNL::DNLID> selectRequiredBuilderOutputsForTest(
    const std::vector<naja::DNL::DNLID>& collectedOutputs,
    const std::unordered_set<naja::DNL::DNLID>& topOutputTerms,
    const std::vector<naja::DNL::DNLID>& sequentialDependencyTerms,
    const std::unordered_set<naja::DNL::DNLID>& prunedBuilderOutputTerms) {
  const std::unordered_set<naja::DNL::DNLID> sequentialDependencySet(
      sequentialDependencyTerms.begin(), sequentialDependencyTerms.end());
  std::vector<naja::DNL::DNLID> filteredOutputs;
  filteredOutputs.reserve(collectedOutputs.size());

  for (const auto outputTermID : collectedOutputs) {
    if (prunedBuilderOutputTerms.find(outputTermID) !=
        prunedBuilderOutputTerms.end()) {
      continue;
    }
    if (topOutputTerms.find(outputTermID) != topOutputTerms.end() ||
        sequentialDependencySet.find(outputTermID) != sequentialDependencySet.end()) {
      filteredOutputs.push_back(outputTermID);
    }
  }

  return filteredOutputs;
}

namespace {

std::string getTerminalDisplayNameForTest(
    const naja::DNL::DNLTerminalFull& terminal) {
  std::ostringstream oss;
  const auto pathNames = terminal.getDNLInstance().getPath().getPathNames();
  for (const auto& name : pathNames) {
    oss << name.getString() << ".";
  }
  oss << terminal.getSnlBitTerm()->getName().getString() << "["
      << terminal.getSnlBitTerm()->getBit() << "]";
  return oss.str();
}

struct DisplayNameQueryForTest {
  static DisplayNameQueryForTest exact(const std::string& displayName) {
    DisplayNameQueryForTest query;
    query.parse(displayName, /*requiresBit=*/true);
    return query;
  }

  static DisplayNameQueryForTest prefix(const std::string& displayPrefix) {
    DisplayNameQueryForTest query;
    query.parse(displayPrefix, /*requiresBit=*/false);
    return query;
  }

  bool canPrefilter() const { return valid; }

  bool matchesLeaf(const naja::DNL::DNLTerminalFull& terminal) const {
    if (!valid) {
      return true;
    }
    auto* bitTerm = terminal.getSnlBitTerm();
    if (bitTerm == nullptr) {
      return false;
    }
    if (bitTerm->getName().getString() != leafName) {
      return false;
    }
    if (!bitText.empty() && std::to_string(bitTerm->getBit()) != bitText) {
      return false;
    }
    return true;
  }

 private:
  void parse(const std::string& displayText, bool requiresBit) {
    const size_t bracket = displayText.rfind('[');
    if (bracket == std::string::npos) {
      return;
    }
    const size_t dot = displayText.rfind('.', bracket);
    if (dot == std::string::npos || dot + 1 >= bracket) {
      return;
    }
    if (requiresBit) {
      const size_t close = displayText.rfind(']');
      if (close == std::string::npos || close + 1 != displayText.size() ||
          close <= bracket + 1) {
        return;
      }
      bitText = displayText.substr(bracket + 1, close - bracket - 1);
    }
    leafName = displayText.substr(dot + 1, bracket - dot - 1);
    valid = !leafName.empty();
  }

  bool valid = false;
  std::string leafName;
  std::string bitText;
};

std::optional<naja::DNL::DNLID> findTermByDisplayNameForTest(
    naja::DNL::DNLFull* dnl,
    const std::string& signalName) {
  const DisplayNameQueryForTest query =
      DisplayNameQueryForTest::exact(signalName);
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;
    }
    // CVA6-scale tests can contain millions of terminals.  Avoid building a
    // hierarchical DNL path unless the cheap leaf-name/bit filter matches.
    if (query.canPrefilter() && !query.matchesLeaf(term)) {
      continue;
    }
    if (getTerminalDisplayNameForTest(term) == signalName) {
      return termID;
    }
  }
  return std::nullopt;
}

std::optional<naja::DNL::DNLID> findFirstTermByDisplayPrefixForTest(
    naja::DNL::DNLFull* dnl,
    const std::string& signalPrefix) {
  const DisplayNameQueryForTest query =
      DisplayNameQueryForTest::prefix(signalPrefix);
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;
    }
    if (query.canPrefilter() && !query.matchesLeaf(term)) {
      continue;
    }
    if (getTerminalDisplayNameForTest(term).rfind(signalPrefix, 0) == 0) {
      return termID;
    }
  }
  return std::nullopt;
}

std::optional<naja::DNL::DNLID> findBuildableOutputRootForTest(
    naja::DNL::DNLFull* dnl,
    naja::DNL::DNLID requestedTermID,
    std::vector<std::string>* chain = nullptr) {
  std::unordered_set<naja::DNL::DNLID> visitedTerms;
  naja::DNL::DNLID currentTermID = requestedTermID;
  while (currentTermID != naja::DNL::DNLID_MAX &&
         visitedTerms.insert(currentTermID).second) {
    const auto& currentTerm = dnl->getDNLTerminalFromID(currentTermID);
    if (currentTerm.isNull()) {
      return std::nullopt;
    }
    if (chain != nullptr) {
      chain->push_back(getTerminalDisplayNameForTest(currentTerm));
    }
    if (currentTerm.isTopPort() &&
        currentTerm.getSnlBitTerm()->getDirection() !=
            naja::NL::SNLBitTerm::Direction::Output) {
      return currentTermID;
    }
    if (currentTerm.getSnlBitTerm()->getDirection() ==
        naja::NL::SNLBitTerm::Direction::Output) {
      const auto& inst = currentTerm.getDNLInstance();
      auto* model = inst.getSNLModel();
      if (model != nullptr && naja::NL::NLDB0::isAssign(model)) {
        std::optional<naja::DNL::DNLID> passthroughDriver;
        for (auto* inputBitTerm :
             naja::NL::SNLDesignModeling::getCombinatorialInputs(
                 const_cast<naja::NL::SNLBitTerm*>(currentTerm.getSnlBitTerm()))) {
          if (inputBitTerm == nullptr ||
              inputBitTerm->getDirection() ==
                  naja::NL::SNLBitTerm::Direction::Output) {
            continue;
          }
          const auto& inputTerm = inst.getTerminalFromBitTerm(inputBitTerm);
          if (inputTerm.isNull() || inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
            passthroughDriver.reset();
            break;
          }
          const auto& iso =
              dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
          if (iso.isConstant() || iso.getDrivers().size() != 1) {
            passthroughDriver.reset();
            break;
          }
          if (passthroughDriver.has_value()) {
            passthroughDriver.reset();
            break;
          }
          passthroughDriver = iso.getDrivers().front();
        }
        if (passthroughDriver.has_value()) {
          currentTermID = *passthroughDriver;
          continue;
        }
      }
      return currentTermID;
    }

    const auto isoID = currentTerm.getIsoID();
    if (isoID == naja::DNL::DNLID_MAX) {
      return std::nullopt;
    }
    const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
    if (iso.isConstant() || iso.getDrivers().size() != 1) {
      return std::nullopt;
    }
    currentTermID = iso.getDrivers().front();
  }
  return std::nullopt;
}

struct BuilderOutputProbeForTest {
  std::optional<naja::DNL::DNLID> normalizedRoot;
  std::string normalizedRootName;
  std::string normalizedRootModelName;
  bool hasBuiltExpr = false;
  bool hasSkip = false;
  std::string skipDetail;
  std::vector<std::string> normalizationChain;
  std::vector<std::string> rootSupportTerms;
  std::vector<std::string> rootCombinationalInputs;
  std::vector<std::string> driverSpine;
};

BuilderOutputProbeForTest probeRequestedBuilderOutputForTest(
    naja::DNL::DNLFull* dnl,
    naja::DNL::DNLID requestedTermID) {
  BuilderOutputProbeForTest probe;
  probe.normalizedRoot =
      findBuildableOutputRootForTest(dnl, requestedTermID, &probe.normalizationChain);
  if (!probe.normalizedRoot.has_value()) {
    return probe;
  }
  probe.normalizedRootName =
      getTerminalDisplayNameForTest(dnl->getDNLTerminalFromID(*probe.normalizedRoot));
  const auto& rootTerm = dnl->getDNLTerminalFromID(*probe.normalizedRoot);
  const auto& rootInst = rootTerm.getDNLInstance();
  probe.normalizedRootModelName = rootInst.getSNLModel()->getName().getString();
  for (naja::DNL::DNLID termID = rootInst.getTermIndexes().first;
       termID <= rootInst.getTermIndexes().second; ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull() || term.getSnlBitTerm()->getDirection() ==
                             naja::NL::SNLBitTerm::Direction::Output) {
      continue;
    }
    std::ostringstream support;
    support << getTerminalDisplayNameForTest(term);
    if (term.getIsoID() == naja::DNL::DNLID_MAX) {
      support << " iso=<invalid>";
    } else {
      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID());
      support << " iso=" << iso.getIsoID()
              << " drivers=" << iso.getDrivers().size()
              << " readers=" << iso.getReaders().size()
              << " const0=" << (iso.isConstant0() ? "true" : "false")
              << " const1=" << (iso.isConstant1() ? "true" : "false")
              << " driver_terms=[";
      for (size_t index = 0; index < iso.getDrivers().size(); ++index) {
        if (index != 0) {
          support << ", ";
        }
        const auto& driverTerm = dnl->getDNLTerminalFromID(iso.getDrivers()[index]);
        support << getTerminalDisplayNameForTest(driverTerm)
                << "{dir="
                << static_cast<int>(driverTerm.getSnlBitTerm()->getDirection())
                << ",model="
                << driverTerm.getDNLInstance().getSNLModel()->getName().getString()
                << "}";
      }
      support << "]";
    }
    probe.rootSupportTerms.push_back(support.str());
  }
  for (auto* bitTerm :
       naja::NL::SNLDesignModeling::getCombinatorialInputs(rootTerm.getSnlBitTerm())) {
    if (bitTerm == nullptr) {
      continue;
    }
    const auto& inputTerm = rootInst.getTerminalFromBitTerm(bitTerm);
    if (inputTerm.isNull()) {
      continue;
    }
    std::ostringstream support;
    support << getTerminalDisplayNameForTest(inputTerm);
    if (inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
      support << " iso=<invalid>";
    } else {
      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
      support << " iso=" << iso.getIsoID()
              << " drivers=" << iso.getDrivers().size()
              << " readers=" << iso.getReaders().size()
              << " const0=" << (iso.isConstant0() ? "true" : "false")
              << " const1=" << (iso.isConstant1() ? "true" : "false")
              << " driver_terms=[";
      for (size_t index = 0; index < iso.getDrivers().size(); ++index) {
        if (index != 0) {
          support << ", ";
        }
        const auto& driverTerm = dnl->getDNLTerminalFromID(iso.getDrivers()[index]);
        support << getTerminalDisplayNameForTest(driverTerm)
                << "{dir="
                << static_cast<int>(driverTerm.getSnlBitTerm()->getDirection())
                << ",model="
                << driverTerm.getDNLInstance().getSNLModel()->getName().getString()
                << "}";
      }
      support << "]";
    }
    probe.rootCombinationalInputs.push_back(support.str());
  }
  {
    std::unordered_set<naja::DNL::DNLID> visited;
    naja::DNL::DNLID currentTermID = *probe.normalizedRoot;
    while (visited.insert(currentTermID).second) {
      const auto& currentTerm = dnl->getDNLTerminalFromID(currentTermID);
      std::ostringstream step;
      step << getTerminalDisplayNameForTest(currentTerm)
           << "{model="
           << currentTerm.getDNLInstance().getSNLModel()->getName().getString()
           << "}";
      probe.driverSpine.push_back(step.str());

      std::optional<naja::DNL::DNLID> nextDriver;
      bool ambiguousNext = false;
      const auto& currentInst = currentTerm.getDNLInstance();
      for (auto* bitTerm : naja::NL::SNLDesignModeling::getCombinatorialInputs(
               const_cast<naja::NL::SNLBitTerm*>(currentTerm.getSnlBitTerm()))) {
        if (bitTerm == nullptr ||
            bitTerm->getDirection() ==
                naja::NL::SNLBitTerm::Direction::Output) {
          continue;
        }
        const auto& inputTerm = currentInst.getTerminalFromBitTerm(bitTerm);
        if (inputTerm.isNull() || inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
          ambiguousNext = true;
          nextDriver.reset();
          break;
        }
        const auto& iso =
            dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
        if (iso.isConstant()) {
          continue;
        }
        if (iso.getDrivers().size() != 1) {
          ambiguousNext = true;
          nextDriver.reset();
          break;
        }
        if (nextDriver.has_value()) {
          ambiguousNext = true;
          nextDriver.reset();
          break;
        }
        nextDriver = iso.getDrivers().front();
      }
      if (ambiguousNext || !nextDriver.has_value()) {
        break;
      }
      currentTermID = *nextDriver;
    }
  }

  KEPLER_FORMAL::BuildPrimaryOutputClauses builder;
  builder.collect();
  builder.setOutputs({*probe.normalizedRoot});
  builder.build();

  const auto& outputs = builder.getOutputs();
  const auto& exprs = builder.getPOs();
  for (size_t index = 0; index < outputs.size(); ++index) {
    if (outputs[index] != *probe.normalizedRoot) {
      continue;
    }
    probe.hasBuiltExpr =
        exprs[index] != nullptr && exprs[index]->isValid();
    break;
  }
  if (const auto skippedIt = builder.getSkippedOutputs().find(*probe.normalizedRoot);
      skippedIt != builder.getSkippedOutputs().end()) {
    probe.hasSkip = true;
    probe.skipDetail = skippedIt->second.detail;
  }
  return probe;
}

std::optional<BuilderOutputProbeForTest>
findFirstBuildableOutputProbeByDisplayPrefixForTest(
    naja::DNL::DNLFull* dnl,
    const std::string& signalPrefix) {
  const DisplayNameQueryForTest query =
      DisplayNameQueryForTest::prefix(signalPrefix);
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;
    }
    // Generated CVA6 memory ports can contain multiple WE bits.  Newer Naja
    // frontend lowering may make an earlier bit normalize through a skipped
    // temporary, so pick the first matching bit that the real clause builder
    // can materialize instead of tying the regression to terminal ordering.
    if (query.canPrefilter() && !query.matchesLeaf(term)) {
      continue;
    }
    if (getTerminalDisplayNameForTest(term).rfind(signalPrefix, 0) != 0) {
      continue;
    }
    BuilderOutputProbeForTest probe =
        probeRequestedBuilderOutputForTest(dnl, termID);
    if (probe.normalizedRoot.has_value() && probe.hasBuiltExpr &&
        !probe.hasSkip) {
      return probe;
    }
  }
  return std::nullopt;
}

std::vector<naja::DNL::DNLID> resolveTermsByKeyForTest(
    naja::DNL::DNLFull* dnl,
    const std::vector<SignalKey>& keys) {
  std::vector<naja::DNL::DNLID> resolved;
  resolved.reserve(keys.size());
  for (const auto& key : keys) {
    if (auto termID = findTermByKeyForTest(dnl, key); termID.has_value()) {
      resolved.push_back(*termID);
    }
  }
  return resolved;
}

std::string formatConeTermForTest(naja::DNL::DNLFull* dnl,
                                  naja::DNL::DNLID termID) {
  const auto& term = dnl->getDNLTerminalFromID(termID);
  if (term.isNull()) {
    return "<null>";
  }
  if (term.getIsoID() == naja::DNL::DNLID_MAX) {
    return getTerminalDisplayNameForTest(term);
  }

  const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID());
  if (iso.isConstant0()) {
    return "Constant 0";
  }
  if (iso.isConstant1()) {
    return "Constant 1";
  }
  return getTerminalDisplayNameForTest(term);
}

ConeTraceForTest buildConeTraceForTest(
    naja::DNL::DNLFull* dnl,
    naja::DNL::DNLID seedTermID,
    const std::vector<naja::DNL::DNLID>& environmentInputs) {
  ConeTraceForTest trace;
  std::vector<bool> isEnvironmentInput(dnl->getDNLTerms().size(), false);
  for (const auto termID : environmentInputs) {
    if (termID < isEnvironmentInput.size()) {
      isEnvironmentInput[termID] = true;
    }
  }

  const auto seedIsoID = dnl->getDNLTerminalFromID(seedTermID).getIsoID();
  if (seedIsoID == naja::DNL::DNLID_MAX) {
    return trace;
  }

  std::vector<naja::DNL::DNLID> currentIsos = {seedIsoID};
  std::unordered_set<naja::DNL::DNLID> visitedIsos;
  while (!currentIsos.empty()) {
    std::set<std::string> levelTerms;
    std::vector<naja::DNL::DNLID> nextIsos;

    for (const auto isoID : currentIsos) {
      if (isoID == naja::DNL::DNLID_MAX || !visitedIsos.insert(isoID).second) {
        continue;
      }

      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      if (iso.isConstant0()) {
        levelTerms.insert("Constant 0");
        continue;
      }
      if (iso.isConstant1()) {
        levelTerms.insert("Constant 1");
        continue;
      }

      for (const auto driver : iso.getDrivers()) {
        if (driver == naja::DNL::DNLID_MAX) {
          continue;
        }

        const auto& driverTerm = dnl->getDNLTerminalFromID(driver);
        if (driverTerm.isNull()) {
          continue;
        }

        levelTerms.insert(formatConeTermForTest(dnl, driver));
        if (driver < isEnvironmentInput.size() && isEnvironmentInput[driver]) {
          continue;
        }

        const auto& inst = driverTerm.getDNLInstance();
        for (naja::DNL::DNLID termID = inst.getTermIndexes().first;
             termID != naja::DNL::DNLID_MAX && termID <= inst.getTermIndexes().second;
             ++termID) {
          const auto& term = dnl->getDNLTerminalFromID(termID);
          if (term.isNull()) {
            continue;
          }
          if (term.getSnlBitTerm()->getDirection() ==
              naja::NL::SNLBitTerm::Direction::Output) {
            continue;
          }
          if (term.getIsoID() != naja::DNL::DNLID_MAX) {
            nextIsos.push_back(term.getIsoID());
          }
        }
      }
    }

    if (!levelTerms.empty()) {
      std::vector<std::string> orderedTerms(levelTerms.begin(), levelTerms.end());
      trace.allTerms.insert(orderedTerms.begin(), orderedTerms.end());
      trace.levels.push_back(std::move(orderedTerms));
    }

    std::sort(nextIsos.begin(), nextIsos.end());
    nextIsos.erase(std::unique(nextIsos.begin(), nextIsos.end()), nextIsos.end());
    currentIsos = std::move(nextIsos);
  }

  return trace;
}

ConeDiffReportForTest buildConeDiffReportForTest(
    naja::NL::SNLDesign* top,
    const std::string& differenceSignal,
    const std::vector<SignalKey>& environmentInputs) {
  ConeDiffReportForTest report;
  ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();

  const auto seedTermID = findTermByDisplayNameForTest(dnl, differenceSignal);
  if (!seedTermID.has_value()) {
    report.error =
        "could not resolve the differing SEC signal back into the DNL";
    return report;
  }

  report.trace = buildConeTraceForTest(
      dnl, *seedTermID, resolveTermsByKeyForTest(dnl, environmentInputs));
  return report;
}

std::string formatConeTracebackForTest(
    const KInductionResult::CounterexampleWitness& witness,
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1) {
  if (witness.outputMismatches.empty()) {
    return "";
  }
  const auto& differencePoint = witness.outputMismatches.front();

  std::ostringstream oss;
  oss << "Traceback for first differing point `" << differencePoint.signal
      << "` at cycle " << witness.badFrame << ":\n";

  try {
    const auto report0 = buildConeDiffReportForTest(
        top0, differencePoint.signal, model0.environmentInputs);
    const auto report1 = buildConeDiffReportForTest(
        top1, differencePoint.signal, model1.environmentInputs);

    if (!report0.error.empty() || !report1.error.empty()) {
      oss << "  Cone traceback unavailable: ";
      if (!report0.error.empty()) {
        oss << "design0 " << report0.error;
      }
      if (!report0.error.empty() && !report1.error.empty()) {
        oss << "; ";
      }
      if (!report1.error.empty()) {
        oss << "design1 " << report1.error;
      }
      oss << "\n";
      return oss.str();
    }

    oss << "  design0 cone to environment inputs:\n"
        << formatConeLevelsForTest(report0.trace.levels);
    oss << "  design1 cone to environment inputs:\n"
        << formatConeLevelsForTest(report1.trace.levels);

    constexpr size_t kMaxDiffTerms = 20;
    const auto onlyInDesign0 =
        setDifferenceForTest(report0.trace.allTerms, report1.trace.allTerms);
    const auto onlyInDesign1 =
        setDifferenceForTest(report1.trace.allTerms, report0.trace.allTerms);
    oss << "  cone terms only in design0: "
        << formatStringListForTest(onlyInDesign0, kMaxDiffTerms) << "\n";
    oss << "  cone terms only in design1: "
        << formatStringListForTest(onlyInDesign1, kMaxDiffTerms) << "\n";
  } catch (const std::exception& e) {
    oss << "  Cone traceback unavailable: " << e.what() << "\n";
  }

  return oss.str();
}

}  // namespace

}  // namespace KEPLER_FORMAL::SEC::detail

namespace {

enum class MalformedSequentialExpression {
  InvalidRoot,
  UnmappedTerminal,
  UnmappedState,
  StateWithoutOutput,
  OutOfRangeOperand,
};

class SequentialEquivalenceStrategyTests : public ::testing::Test {
 protected:
  void expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression fault,
      const char* expectedReason);

  void expectUnreferencedSequentialStateWithoutOutputIgnored();

  void TearDown() override {
    naja::DNL::destroy();
    if (auto* universe = NLUniverse::get()) {
      universe->destroy();
    }
    KEPLER_FORMAL::Tree2BoolExpr::iso2boolExpr_.clear();
    KEPLER_FORMAL::BoolExprCache::destroy();
  }
};

SequentialEquivalenceStrategy makeBinarySecStrategy(
    naja::NL::SNLDesign* top0,
    naja::NL::SNLDesign* top1,
    SecEngine engine = SecEngine::Pdr) {
  return SequentialEquivalenceStrategy(
      top0,
      top1,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      engine,
      SecEncoding::Binary);
}

SequentialEquivalenceStrategy makeBinaryExtractedSecStrategy(
    SecEngine engine = SecEngine::Pdr) {
  return makeBinarySecStrategy(nullptr, nullptr, engine);
}

class ScopedEnvVar {
 public:
  ScopedEnvVar(const char* name, const char* value)
      : name_(name) {
    if (const char* current = std::getenv(name_); current != nullptr) {
      previousValue_ = current;
    }
    setenv(name_, value, 1);
  }

  ~ScopedEnvVar() {
    if (previousValue_.has_value()) {
      setenv(name_, previousValue_->c_str(), 1);
    } else {
      unsetenv(name_);
    }
  }

 private:
  const char* name_;
  std::optional<std::string> previousValue_;
};

class ScopedUnsetEnvVar {
 public:
  explicit ScopedUnsetEnvVar(const char* name)
      : name_(name) {
    if (const char* current = std::getenv(name_); current != nullptr) {
      previousValue_ = current;
    }
    unsetenv(name_);
  }

  ~ScopedUnsetEnvVar() {
    if (previousValue_.has_value()) {
      setenv(name_, previousValue_->c_str(), 1);
    } else {
      unsetenv(name_);
    }
  }

 private:
  const char* name_;
  std::optional<std::string> previousValue_;
};

// Synthetic tests below do not always build a Naja universe. Production SEC
// keys come from NLName::getID() on real terminals; this local allocator only
// gives those unit-only artificial keys stable, collision-free identities.
naja::NL::NLID::DesignObjectID makeSyntheticSignalNameID(
    const std::string& name) {
  static std::unordered_map<std::string, naja::NL::NLID::DesignObjectID> ids;
  const auto nextID =
      static_cast<naja::NL::NLID::DesignObjectID>(ids.size() + 1);
  return ids.emplace(name, nextID).first->second;
}

SignalKey makeSignalKey(const std::string& name) {
  SignalKey key;
  const auto nameID = makeSyntheticSignalNameID(name);
  key.first.push_back(nameID);
  key.second.push_back(nameID);
  return key;
}

BoolExpr* makeOrChain(const std::vector<size_t>& vars) {
  BoolExpr* expr = BoolExpr::createFalse();
  for (const auto var : vars) {
    expr = BoolExpr::Or(expr, BoolExpr::Var(var));
  }
  return expr;
}

BoolExpr* makeRepeatedSmallSupportCone(size_t varA, size_t varB, size_t depth) {
  BoolExpr* toggle = BoolExpr::And(BoolExpr::Var(varA), BoolExpr::Var(varB));
  BoolExpr* expr = BoolExpr::Var(varA);
  for (size_t i = 0; i < depth; ++i) {
    expr = BoolExpr::Xor(expr, toggle);
  }
  return expr;
}

SequentialDesignModel makeCombinationalExtractedModel(BoolExpr* outputExpr) {
  SequentialDesignModel model;
  const SignalKey inputKey = makeSignalKey("in");
  const SignalKey outputKey = makeSignalKey("out");
  model.environmentInputs = {inputKey};
  model.topInputKeys = {inputKey};
  model.topOutputKeys = {outputKey};
  model.allObservedOutputs = {outputKey};
  model.observedOutputs = {outputKey};
  model.inputVarByKey.emplace(inputKey, 2);
  model.displayNameByKey.emplace(inputKey, "in[0]");
  model.displayNameByKey.emplace(outputKey, "out[0]");
  model.observedOutputExprByKey.emplace(outputKey, outputExpr);
  return model;
}

KInductionProblem makeDualRailComplementedOutputProblemForTest() {
  constexpr size_t p0One = 2;
  constexpr size_t p0Zero = 3;
  constexpr size_t c0One = 4;
  constexpr size_t c0Zero = 5;
  constexpr size_t p1One = 6;
  constexpr size_t p1Zero = 7;
  constexpr size_t c1One = 8;
  constexpr size_t c1Zero = 9;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {p0One, p0Zero, c0One, c0Zero};
  problem.state1Symbols = {p1One, p1Zero, c1One, c1Zero};
  problem.allSymbols = {
      p0One, p0Zero, c0One, c0Zero, p1One, p1Zero, c1One, c1Zero};
  problem.dualRailStatePairs = {
      {p0One, p0Zero}, {c0One, c0Zero}, {p1One, p1Zero}, {c1One, c1Zero}};
  problem.sameFrameStateEqualityPairs0 = {{c0One, p0Zero}, {c0Zero, p0One}};
  problem.sameFrameStateEqualityPairs1 = {{c1One, p1Zero}, {c1Zero, p1One}};

  for (const auto symbol : problem.state0Symbols) {
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
  }
  for (const auto symbol : problem.state1Symbols) {
    problem.transitions1.emplace_back(symbol, BoolExpr::Var(symbol));
  }

  // This fixture checks the allowed same-design rail relation only. It must
  // not assume any by-name relation between design0 and design1 internals.
  BoolExpr* complementedOutputEquality = BoolExpr::And(
      makeEqualityExpr(BoolExpr::Var(c0One), BoolExpr::Var(p0Zero)),
      makeEqualityExpr(BoolExpr::Var(c0Zero), BoolExpr::Var(p0One)));
  problem.observedOutputNames = {"complemented_rail_output"};
  problem.observedOutputExprs0 = {complementedOutputEquality};
  problem.observedOutputExprs1 = {BoolExpr::createTrue()};
  problem.property = complementedOutputEquality;
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = complementedOutputEquality;
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);
  problem.totalStateCount = problem.state0Symbols.size() + problem.state1Symbols.size();
  return problem;
}

KInductionProblem makeDualRailLocalFalseInvariantProblemForTest(
    size_t outputCount = 1) {
  constexpr size_t state = 2;
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(state));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{state, BoolExpr::createFalse()}};

  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < outputCount; ++output) {
    problem.observedOutputNames.push_back("out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(state));
    problem.observedOutputExprs1.push_back(BoolExpr::createFalse());
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(
            problem.observedOutputExprs0.back(),
            problem.observedOutputExprs1.back()));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

void addStateBitForTest(SequentialDesignModel& model,
                        const SignalKey& key,
                        size_t localVar,
                        const std::string& displayName,
                        BoolExpr* nextState) {
  model.stateBits.push_back(key);
  model.inputVarByKey.emplace(key, localVar);
  model.displayNameByKey.emplace(key, displayName);
  model.nextStateExprByStateKey.emplace(key, nextState);
}

struct LargeDualRailResidualCase {
  SequentialDesignModel model0;
  SequentialDesignModel model1;
  size_t residualOutputs = 0;
};

LargeDualRailResidualCase makeLargeDualRailResidualCaseForTest(
    const std::string& prefix,
    size_t residualOutputs,
    size_t stateBitsPerDesign = 1,
    bool includeImpliedOutput = true) {
  const SignalKey implied = makeSignalKey(prefix + "ImpliedOut");

  LargeDualRailResidualCase testCase;
  testCase.residualOutputs = residualOutputs;
  size_t nextLocalVar = 2;
  for (size_t i = 0; i < stateBitsPerDesign; ++i) {
    const SignalKey state0 =
        makeSignalKey(prefix + "State0_" + std::to_string(i));
    const SignalKey state1 =
        makeSignalKey(prefix + "State1_" + std::to_string(i));
    const size_t stateVar = nextLocalVar++;
    addStateBitForTest(
        testCase.model0,
        state0,
        stateVar,
        prefix + "_large_residual_state0[" + std::to_string(i) + "]",
        BoolExpr::Var(stateVar));
    addStateBitForTest(
        testCase.model1,
        state1,
        stateVar,
        prefix + "_large_residual_state1[" + std::to_string(i) + "]",
        BoolExpr::Var(stateVar));
  }
  if (includeImpliedOutput) {
    testCase.model0.allObservedOutputs.push_back(implied);
    testCase.model0.observedOutputs.push_back(implied);
    testCase.model0.displayNameByKey.emplace(implied, "implied_out[0]");
    testCase.model0.observedOutputExprByKey.emplace(
        implied, BoolExpr::createTrue());

    testCase.model1.allObservedOutputs.push_back(implied);
    testCase.model1.observedOutputs.push_back(implied);
    testCase.model1.displayNameByKey.emplace(implied, "implied_out[0]");
    testCase.model1.observedOutputExprByKey.emplace(
        implied, BoolExpr::createTrue());
  }

  for (size_t i = 0; i < residualOutputs; ++i) {
    const SignalKey out =
        makeSignalKey(prefix + "ResidualOut" + std::to_string(i));
    const std::string outputName =
        "large_residual_out[" + std::to_string(i) + "]";
    testCase.model0.allObservedOutputs.push_back(out);
    testCase.model0.observedOutputs.push_back(out);
    testCase.model0.displayNameByKey.emplace(out, outputName);
    testCase.model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(2));

    testCase.model1.allObservedOutputs.push_back(out);
    testCase.model1.observedOutputs.push_back(out);
    testCase.model1.displayNameByKey.emplace(out, outputName);
    testCase.model1.observedOutputExprByKey.emplace(
        out, BoolExpr::createFalse());
  }

  return testCase;
}

struct DelayedRailMismatchModels {
  SequentialDesignModel model0;
  SequentialDesignModel model1;
};

struct WideFrameZeroMismatchModels {
  SequentialDesignModel model0;
  SequentialDesignModel model1;
};

WideFrameZeroMismatchModels makeWideFrameZeroMismatchModelsForTest(
    size_t outputCount,
    size_t dummyStateCount) {
  const SignalKey input = makeSignalKey("wideFrameZeroInput");
  WideFrameZeroMismatchModels models;
  models.model0.environmentInputs = {input};
  models.model1.environmentInputs = {input};
  models.model0.inputVarByKey.emplace(input, 2);
  models.model1.inputVarByKey.emplace(input, 2);
  models.model0.displayNameByKey.emplace(input, "wide_frame_zero_in[0]");
  models.model1.displayNameByKey.emplace(input, "wide_frame_zero_in[0]");

  size_t nextLocalVar = 3;
  for (size_t i = 0; i < dummyStateCount; ++i) {
    const SignalKey state0 =
        makeSignalKey("wideFrameZeroState0_" + std::to_string(i));
    const SignalKey state1 =
        makeSignalKey("wideFrameZeroState1_" + std::to_string(i));
    addStateBitForTest(
        models.model0,
        state0,
        nextLocalVar,
        "wide_frame_zero_state[" + std::to_string(i) + "]",
        BoolExpr::Var(nextLocalVar));
    addStateBitForTest(
        models.model1,
        state1,
        nextLocalVar,
        "wide_frame_zero_state[" + std::to_string(i) + "]",
        BoolExpr::Var(nextLocalVar));
    ++nextLocalVar;
  }

  for (size_t i = 0; i + 1 < outputCount; ++i) {
    const SignalKey output =
        makeSignalKey("wideFrameZeroStableOut" + std::to_string(i));
    const std::string outputName =
        "wide_frame_zero_stable[" + std::to_string(i) + "]";
    models.model0.allObservedOutputs.push_back(output);
    models.model0.observedOutputs.push_back(output);
    models.model0.displayNameByKey.emplace(output, outputName);
    models.model0.observedOutputExprByKey.emplace(output, BoolExpr::createFalse());

    models.model1.allObservedOutputs.push_back(output);
    models.model1.observedOutputs.push_back(output);
    models.model1.displayNameByKey.emplace(output, outputName);
    models.model1.observedOutputExprByKey.emplace(output, BoolExpr::createFalse());
  }

  const SignalKey probe = makeSignalKey("wideFrameZeroProbe");
  models.model0.allObservedOutputs.push_back(probe);
  models.model0.observedOutputs.push_back(probe);
  models.model0.displayNameByKey.emplace(probe, "wide_frame_zero_probe[0]");
  models.model0.observedOutputExprByKey.emplace(probe, BoolExpr::Var(2));

  models.model1.allObservedOutputs.push_back(probe);
  models.model1.observedOutputs.push_back(probe);
  models.model1.displayNameByKey.emplace(probe, "wide_frame_zero_probe[0]");
  models.model1.observedOutputExprByKey.emplace(
      probe, BoolExpr::Not(BoolExpr::Var(2)));
  return models;
}

SequentialDesignModel makeDelayedRailMismatchModelForTest(
    const std::string& prefix,
    const SignalKey& output,
    const std::string& outputName,
    bool seedNextValue,
    size_t dummyStateCount) {
  SequentialDesignModel model;
  model.allObservedOutputs = {output};
  model.observedOutputs = {output};
  model.displayNameByKey.emplace(output, outputName);

  size_t nextLocalVar = 2;
  const SignalKey seed = makeSignalKey(prefix + "Seed");
  const SignalKey stage0 = makeSignalKey(prefix + "Stage0");
  const SignalKey stage1 = makeSignalKey(prefix + "Stage1");

  const size_t seedVar = nextLocalVar++;
  addStateBitForTest(
      model,
      seed,
      seedVar,
      prefix + ".seed_q[0]",
      seedNextValue ? BoolExpr::createTrue() : BoolExpr::createFalse());

  const size_t stage0Var = nextLocalVar++;
  addStateBitForTest(
      model,
      stage0,
      stage0Var,
      prefix + ".stage0_q[0]",
      BoolExpr::Var(seedVar));

  const size_t stage1Var = nextLocalVar++;
  addStateBitForTest(
      model,
      stage1,
      stage1Var,
      prefix + ".stage1_q[0]",
      BoolExpr::Var(stage0Var));
  model.observedOutputExprByKey.emplace(output, BoolExpr::Var(seedVar));

  for (size_t i = 0; i < dummyStateCount; ++i) {
    const SignalKey dummy = makeSignalKey(
        prefix + "Dummy" + std::to_string(i));
    const size_t dummyVar = nextLocalVar++;
    // The dummies keep the test above the old small-PDR certificate limit while
    // staying outside the output COI, matching the compact CSR regression shape.
    addStateBitForTest(
        model,
        dummy,
        dummyVar,
        prefix + ".dummy_q[" + std::to_string(i) + "]",
        BoolExpr::Var(dummyVar));
  }
  return model;
}

DelayedRailMismatchModels makeDelayedRailMismatchModelsForTest(
    size_t dummyStateCount) {
  const SignalKey output = makeSignalKey("dualRailDelayedPdrOut");
  DelayedRailMismatchModels models;
  models.model0 = makeDelayedRailMismatchModelForTest(
      "left",
      output,
      "delayed_out[0]",
      true,
      dummyStateCount);
  models.model1 = makeDelayedRailMismatchModelForTest(
      "right",
      output,
      "delayed_out[0]",
      false,
      dummyStateCount);
  return models;
}

DelayedRailMismatchModels makeHeldRailModelsForTest(
    const std::string& prefix,
    std::optional<bool> initialValue0,
    std::optional<bool> initialValue1) {
  const SignalKey output = makeSignalKey(prefix + "Output");
  const SignalKey state0 = makeSignalKey(prefix + "State0");
  const SignalKey state1 = makeSignalKey(prefix + "State1");
  DelayedRailMismatchModels models;

  addStateBitForTest(
      models.model0,
      state0,
      /*symbol=*/2,
      prefix + ".left_q[0]",
      BoolExpr::Var(2));
  models.model0.allObservedOutputs = {output};
  models.model0.observedOutputs = {output};
  models.model0.displayNameByKey.emplace(output, prefix + "_out[0]");
  models.model0.observedOutputExprByKey.emplace(output, BoolExpr::Var(2));
  if (initialValue0.has_value()) {
    models.model0.initialStateValueByKey.emplace(state0, *initialValue0);
  }

  addStateBitForTest(
      models.model1,
      state1,
      /*symbol=*/2,
      prefix + ".right_q[0]",
      BoolExpr::Var(2));
  models.model1.allObservedOutputs = {output};
  models.model1.observedOutputs = {output};
  models.model1.displayNameByKey.emplace(output, prefix + "_out[0]");
  models.model1.observedOutputExprByKey.emplace(output, BoolExpr::Var(2));
  if (initialValue1.has_value()) {
    models.model1.initialStateValueByKey.emplace(state1, *initialValue1);
  }
  return models;
}

size_t bitCountForPdrChainStateCount(size_t logicalStateCount) {
  size_t bits = 0;
  size_t encodedStates = 1;
  while (encodedStates < logicalStateCount) {
    encodedStates <<= 1;
    ++bits;
  }
  return std::max<size_t>(bits, 1);
}

BoolExpr* makePdrChainStateExpr(const std::vector<size_t>& symbols,
                                size_t value) {
  BoolExpr* expr = BoolExpr::createTrue();
  for (size_t bit = 0; bit < symbols.size(); ++bit) {
    expr = BoolExpr::And(
        expr,
        (value & (size_t{1} << bit)) != 0
            ? BoolExpr::Var(symbols[bit])
            : BoolExpr::Not(BoolExpr::Var(symbols[bit])));
  }
  return BoolExpr::simplify(expr);
}

BoolExpr* makeSaturatingPdrChainNextBitExpr(
    const std::vector<size_t>& symbols,
    size_t logicalStateCount,
    size_t bitIndex) {
  BoolExpr* expr = BoolExpr::createFalse();
  for (size_t logicalState = 0; logicalState < logicalStateCount;
       ++logicalState) {
    const size_t nextLogicalState =
        logicalState + 1 < logicalStateCount ? logicalState + 1
                                             : logicalState;
    if ((nextLogicalState & (size_t{1} << bitIndex)) == 0) {
      continue;
    }
    expr = BoolExpr::Or(expr, makePdrChainStateExpr(symbols, logicalState));
  }
  return BoolExpr::simplify(expr);
}

KInductionProblem buildLinearChainSecProblem(size_t logicalStateCount) {
  const size_t bitCount = bitCountForPdrChainStateCount(logicalStateCount);

  KInductionProblem problem;
  problem.state0Symbols.reserve(bitCount);
  problem.state1Symbols.reserve(bitCount);
  problem.allSymbols.reserve(bitCount * 2);

  size_t nextSymbol = 2;
  for (size_t bit = 0; bit < bitCount; ++bit) {
    problem.state0Symbols.push_back(nextSymbol++);
  }
  for (size_t bit = 0; bit < bitCount; ++bit) {
    problem.state1Symbols.push_back(nextSymbol++);
  }
  problem.allSymbols.insert(
      problem.allSymbols.end(), problem.state0Symbols.begin(), problem.state0Symbols.end());
  problem.allSymbols.insert(
      problem.allSymbols.end(), problem.state1Symbols.begin(), problem.state1Symbols.end());

  for (size_t bit = 0; bit < bitCount; ++bit) {
    problem.transitions0.emplace_back(
        problem.state0Symbols[bit],
        makeSaturatingPdrChainNextBitExpr(
            problem.state0Symbols, logicalStateCount, bit));
    problem.transitions1.emplace_back(
        problem.state1Symbols[bit],
        makeSaturatingPdrChainNextBitExpr(
            problem.state1Symbols, logicalStateCount, bit));
  }

  problem.initialCondition = BoolExpr::And(
      makePdrChainStateExpr(problem.state0Symbols, 0),
      makePdrChainStateExpr(problem.state1Symbols, 0));
  problem.initializedStateCount = problem.allSymbols.size();
  problem.totalStateCount = problem.allSymbols.size();
  problem.observedOutputExprs0 = {
      makePdrChainStateExpr(problem.state0Symbols, logicalStateCount - 1)};
  problem.observedOutputExprs1 = {
      makePdrChainStateExpr(problem.state1Symbols, logicalStateCount - 1)};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0.front(), problem.observedOutputExprs1.front());
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

KInductionProblem buildSharedPdrNarrowProbeProblem(
    size_t decoyPairCount = 1,
    bool decoysReachable = true,
    bool conjunctiveDecoyBad = false) {
  KInductionProblem problem = buildLinearChainSecProblem(4);
  size_t nextSymbol = problem.allSymbols.back() + 1;
  BoolExpr* broadProperty = problem.property;
  BoolExpr* decoyBad = BoolExpr::createTrue();
  for (size_t pair = 0; pair < decoyPairCount; ++pair) {
    const size_t decoyFirst = nextSymbol++;
    const size_t decoyDelayed = nextSymbol++;
    problem.state0Symbols.push_back(decoyFirst);
    problem.state0Symbols.push_back(decoyDelayed);
    problem.allSymbols.push_back(decoyFirst);
    problem.allSymbols.push_back(decoyDelayed);
    problem.transitions0.emplace_back(
        decoyFirst,
        decoysReachable ? BoolExpr::createTrue()
                        : BoolExpr::createFalse());
    problem.transitions0.emplace_back(decoyDelayed, BoolExpr::Var(decoyFirst));
    problem.initialCondition = BoolExpr::And(
        problem.initialCondition,
        BoolExpr::And(
            BoolExpr::Not(BoolExpr::Var(decoyFirst)),
            BoolExpr::Not(BoolExpr::Var(decoyDelayed))));
    if (conjunctiveDecoyBad) {
      decoyBad = BoolExpr::And(decoyBad, BoolExpr::Var(decoyDelayed));
    } else {
      broadProperty = BoolExpr::And(
          broadProperty, BoolExpr::Not(BoolExpr::Var(decoyDelayed)));
    }
  }
  if (conjunctiveDecoyBad) {
    broadProperty = BoolExpr::And(
        broadProperty, BoolExpr::Not(BoolExpr::simplify(decoyBad)));
  }
  problem.initialCondition = BoolExpr::simplify(problem.initialCondition);
  problem.initializedStateCount += 2 * decoyPairCount;
  problem.totalStateCount += 2 * decoyPairCount;
  problem.usesDualRailStateEncoding = true;
  problem.usesStrictDualRailEqualityProperty = true;

  // The default broad parent fails when its independent two-cycle decoy rises.
  // The unreachable conjunctive variant instead creates a wide safe context
  // for exercising the narrow-solver policy.
  problem.property = BoolExpr::simplify(broadProperty);
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

KInductionProblem buildCraigResetSecProblem(bool equivalent) {
  constexpr size_t reset = 2;
  constexpr size_t data = 3;
  constexpr size_t state0 = 4;
  constexpr size_t state1 = 5;

  KInductionProblem problem;
  problem.environmentInputNames = {"reset", "data"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {reset, data};
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.allSymbols = {reset, data, state0, state1};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.observedOutputExprs0 = {BoolExpr::Var(state0)};
  problem.observedOutputExprs1 = {BoolExpr::Var(state1)};
  problem.transitions0 = {{
      state0,
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(reset)),
                    BoolExpr::Var(data))}};
  problem.transitions1 = {{
      state1,
      BoolExpr::And(
          BoolExpr::Not(BoolExpr::Var(reset)),
          equivalent ? BoolExpr::Var(data)
                     : BoolExpr::Not(BoolExpr::Var(data)))}};
  problem.property =
      makeEqualityExpr(BoolExpr::Var(state0), BoolExpr::Var(state1));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.usesDualRailStateEncoding = true;
  problem.totalStateCount = 13;
  return problem;
}

InterpolantRegion makeStateLiteralCraigRegion(size_t symbol, bool positive) {
  InterpolantRegion region;
  region.type = InterpolantRegion::Type::Normal;
  region.root = {true, symbol, positive};
  return region;
}

BoolExpr* makeConjunctionOfVars(const std::vector<size_t>& symbols) {
  BoolExpr* expr = BoolExpr::createTrue();
  for (const size_t symbol : symbols) {
    expr = BoolExpr::And(expr, BoolExpr::Var(symbol));
  }
  return BoolExpr::simplify(expr);
}

KInductionProblem buildWideSharedConeImcProblem(size_t outputCount,
                                               size_t sharedSupportCount) {
  constexpr size_t firstSharedSymbol = 2;
  const size_t firstOutputSymbol = firstSharedSymbol + sharedSupportCount;

  KInductionProblem problem;
  std::vector<size_t> sharedSupport;
  sharedSupport.reserve(sharedSupportCount);
  problem.state0Symbols.reserve(sharedSupportCount + outputCount);
  problem.allSymbols.reserve(sharedSupportCount + outputCount);
  BoolExpr* init = BoolExpr::createTrue();
  for (size_t index = 0; index < sharedSupportCount + outputCount; ++index) {
    const size_t symbol = firstSharedSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
    if (index < sharedSupportCount) {
      sharedSupport.push_back(symbol);
    }
  }

  BoolExpr* sharedCone = makeConjunctionOfVars(sharedSupport);
  BoolExpr* property = BoolExpr::createTrue();
  for (size_t output = 0; output < outputCount; ++output) {
    const size_t outputSymbol = firstOutputSymbol + output;
    problem.observedOutputNames.push_back("wide_out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(
        BoolExpr::And(sharedCone, BoolExpr::Var(outputSymbol)));
    problem.observedOutputExprs1.push_back(
        BoolExpr::And(sharedCone, BoolExpr::Not(BoolExpr::Var(outputSymbol))));
    property = BoolExpr::And(
        property,
        makeEqualityExpr(
            problem.observedOutputExprs0.back(),
            problem.observedOutputExprs1.back()));
  }

  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = problem.allSymbols.size();
  problem.totalStateCount = problem.allSymbols.size();
  problem.usesDualRailStateEncoding = true;
  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

KInductionProblem buildWideSharedConeImcProblem(size_t outputCount) {
  return buildWideSharedConeImcProblem(outputCount, 129);
}

KInductionProblem buildDisjointWideConeImcBatchProblem() {
  constexpr size_t kSupportPerOutput = 129;
  constexpr size_t firstSymbol = 2;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.totalStateCount = kSupportPerOutput * 2;
  problem.state0Symbols.reserve(kSupportPerOutput * 2);
  problem.allSymbols.reserve(kSupportPerOutput * 2);

  for (size_t output = 0; output < 2; ++output) {
    std::vector<size_t> support;
    support.reserve(kSupportPerOutput);
    for (size_t index = 0; index < kSupportPerOutput; ++index) {
      const size_t symbol =
          firstSymbol + output * kSupportPerOutput + index;
      support.push_back(symbol);
      problem.state0Symbols.push_back(symbol);
      problem.allSymbols.push_back(symbol);
    }
    problem.observedOutputNames.push_back(
        "disjoint_wide_out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(makeConjunctionOfVars(support));
    problem.observedOutputExprs1.push_back(BoolExpr::createFalse());
  }

  return problem;
}

KInductionProblem buildProjectionSharedImcBatchProblem(
    size_t sharedTransitionStates = 24,
    size_t outputCount = 2) {
  constexpr size_t firstSymbol = 2;
  const size_t firstOutputState = firstSymbol + sharedTransitionStates;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols.reserve(sharedTransitionStates + outputCount);
  problem.allSymbols.reserve(sharedTransitionStates + outputCount);

  std::vector<size_t> sharedStates;
  sharedStates.reserve(sharedTransitionStates);
  BoolExpr* init = BoolExpr::createTrue();
  for (size_t index = 0; index < sharedTransitionStates; ++index) {
    const size_t symbol = firstSymbol + index;
    sharedStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.initialStateAssignments.push_back({symbol, false});
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }

  BoolExpr* sharedCone = makeConjunctionOfVars(sharedStates);
  BoolExpr* property = BoolExpr::createTrue();
  for (size_t output = 0; output < outputCount; ++output) {
    const size_t outputState = firstOutputState + output;
    problem.state0Symbols.push_back(outputState);
    problem.allSymbols.push_back(outputState);
    problem.initialStateAssignments.push_back({outputState, false});
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(outputState)));
    // Raw output supports are disjoint, but both next-state functions pull in
    // the same transition cone. This mirrors AES text_out bits, where a
    // one-bit bad predicate expands to a much larger shared Craig projection.
    problem.transitions0.emplace_back(
        outputState, sharedCone);
    problem.observedOutputNames.push_back(
        "projection_shared_out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(outputState));
    problem.observedOutputExprs1.push_back(BoolExpr::createFalse());
    property = BoolExpr::And(
        property,
        makeEqualityExpr(
            problem.observedOutputExprs0.back(),
            problem.observedOutputExprs1.back()));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = problem.allSymbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

KInductionProblem buildBootstrapModelGuidedCraigProjectionProblem(
    size_t supportCount = 96,
    bool assignSupportBootstrap = true,
    bool addDualRailPartners = false) {
  constexpr size_t outputState = 2;
  constexpr size_t firstSupportState = 3;
  const size_t firstPartnerState = firstSupportState + supportCount;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols.push_back(outputState);
  problem.allSymbols.push_back(outputState);
  problem.bootstrapStateAssignments.push_back({outputState, false});

  std::vector<size_t> supportStates;
  supportStates.reserve(supportCount);
  for (size_t index = 0; index < supportCount; ++index) {
    const size_t symbol = firstSupportState + index;
    supportStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    if (assignSupportBootstrap) {
      problem.bootstrapStateAssignments.push_back({symbol, false});
    }
    if (addDualRailPartners) {
      const size_t partnerSymbol = firstPartnerState + index;
      problem.state0Symbols.push_back(partnerSymbol);
      problem.allSymbols.push_back(partnerSymbol);
      if (assignSupportBootstrap) {
        problem.bootstrapStateAssignments.push_back({partnerSymbol, true});
      }
      problem.dualRailStatePairs.push_back(
          DualRailSymbolPair{symbol, partnerSymbol});
    }
  }

  problem.transitions0.emplace_back(
      outputState, makeConjunctionOfVars(supportStates));
  problem.observedOutputNames = {"model_guided_out"};
  problem.observedOutputExprs0 = {BoolExpr::Var(outputState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.property = BoolExpr::Not(BoolExpr::Var(outputState));
  problem.bad = BoolExpr::Var(outputState);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildHighFaninCraigProjectionProblemForTest(
    size_t helperTrackedCount = 4,
    size_t decoySupportCount = 96) {
  constexpr size_t outputState = 2;
  constexpr size_t firstHelperState = 3;
  constexpr size_t firstDecoyState = 100;
  const size_t sharedControlState = firstDecoyState + decoySupportCount + 100;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols.push_back(outputState);
  problem.allSymbols.push_back(outputState);
  problem.bootstrapStateAssignments.push_back({outputState, false});

  std::vector<size_t> decoyStates;
  decoyStates.reserve(decoySupportCount);
  for (size_t index = 0; index < decoySupportCount; ++index) {
    const size_t symbol = firstDecoyState + index;
    decoyStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
  }
  problem.state0Symbols.push_back(sharedControlState);
  problem.allSymbols.push_back(sharedControlState);

  BoolExpr* outputNext = BoolExpr::Var(sharedControlState);
  for (const size_t symbol : decoyStates) {
    outputNext = BoolExpr::Or(outputNext, BoolExpr::Var(symbol));
  }
  problem.transitions0.emplace_back(outputState, outputNext);

  for (size_t index = 0; index < helperTrackedCount; ++index) {
    const size_t symbol = firstHelperState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
    // sharedControlState is intentionally a high-id symbol.  A sorted fallback
    // would spend the first slice on decoys; fan-in scoring should rank this
    // shared dependency first.
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(sharedControlState));
  }

  problem.bad = BoolExpr::Var(outputState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildTinyModelGuidedBackfillCraigProjectionProblemForTest(
    size_t decoyPairCount,
    size_t controlCount = 1) {
  constexpr size_t outputState = 2;
  constexpr size_t firstControlState = 3;
  const size_t firstDecoyState = firstControlState + controlCount + 100;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {outputState};
  problem.allSymbols = {outputState};
  problem.bootstrapStateAssignments = {{outputState, false}};

  BoolExpr* controlCone = BoolExpr::createTrue();
  for (size_t index = 0; index < controlCount; ++index) {
    const size_t symbol = firstControlState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
    controlCone = BoolExpr::And(controlCone, BoolExpr::Var(symbol));
  }

  BoolExpr* impossibleDecoyCone = BoolExpr::createFalse();
  for (size_t index = 0; index < decoyPairCount; ++index) {
    const size_t symbol = firstDecoyState + index * 2;
    const size_t partnerSymbol = symbol + 1;
    problem.state0Symbols.push_back(symbol);
    problem.state0Symbols.push_back(partnerSymbol);
    problem.allSymbols.push_back(symbol);
    problem.allSymbols.push_back(partnerSymbol);
    problem.complementedStatePairs0.push_back({symbol, partnerSymbol});
    // Same-design complement semantics makes symbol && partnerSymbol
    // unreachable, but both rails remain in the transition support.
    BoolExpr* contradiction =
        BoolExpr::And(BoolExpr::Var(symbol), BoolExpr::Var(partnerSymbol));
    impossibleDecoyCone = BoolExpr::Or(impossibleDecoyCone, contradiction);
  }

  // The full transition support is large, but the SAT witness can only make
  // progress through controlState.  Tiny model-guided slices should therefore
  // be backfilled by the scored bounded selector.
  problem.transitions0.emplace_back(
      outputState,
      BoolExpr::Or(controlCone, impossibleDecoyCone));
  problem.bad = BoolExpr::Var(outputState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

void addOneHotPdrStateSymbols(KInductionProblem& problem, size_t stateCount) {
  problem.state0Symbols.clear();
  problem.allSymbols.clear();
  problem.state0Symbols.reserve(stateCount);
  problem.allSymbols.reserve(stateCount);
  size_t nextSymbol = 2;
  for (size_t state = 0; state < stateCount; ++state) {
    const size_t symbol = nextSymbol++;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
  }
}

BoolExpr* makeOneHotStateExpr(const std::vector<size_t>& symbols,
                              size_t hotIndex) {
  BoolExpr* expr = BoolExpr::createTrue();
  for (size_t index = 0; index < symbols.size(); ++index) {
    expr = BoolExpr::And(
        expr,
        index == hotIndex ? BoolExpr::Var(symbols[index])
                          : BoolExpr::Not(BoolExpr::Var(symbols[index])));
  }
  return BoolExpr::simplify(expr);
}

void finishOneHotPdrProblem(KInductionProblem& problem, size_t badIndex) {
  problem.initialCondition = makeOneHotStateExpr(problem.state0Symbols, 0);
  problem.initializedStateCount = problem.state0Symbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.bad = BoolExpr::Var(problem.state0Symbols[badIndex]);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
}

KInductionProblem buildClassicPdrOneHotUnreachableBadChainProblem(
    size_t proofDepth) {
  KInductionProblem problem;
  addOneHotPdrStateSymbols(problem, proofDepth + 1);

  for (size_t state = 0; state < problem.state0Symbols.size(); ++state) {
    BoolExpr* nextExpr = BoolExpr::createFalse();
    if (state == 0) {
      nextExpr = BoolExpr::Var(problem.state0Symbols[0]);
    } else if (state > 1) {
      nextExpr = BoolExpr::Var(problem.state0Symbols[state - 1]);
    }
    problem.transitions0.emplace_back(problem.state0Symbols[state], nextExpr);
  }

  // Classic safe PDR shape: state 0 is the only reachable state, while the bad
  // state is fed by an unreachable predecessor chain 1 -> 2 -> ... -> bad.
  finishOneHotPdrProblem(problem, proofDepth);
  return problem;
}

KInductionProblem buildClassicPdrOneHotReachableBadChainProblem(
    size_t badDepth) {
  KInductionProblem problem;
  addOneHotPdrStateSymbols(problem, badDepth + 1);

  for (size_t state = 0; state < problem.state0Symbols.size(); ++state) {
    BoolExpr* nextExpr = BoolExpr::createFalse();
    if (state > 0) {
      nextExpr = BoolExpr::Var(problem.state0Symbols[state - 1]);
    }
    if (state + 1 == problem.state0Symbols.size()) {
      nextExpr = BoolExpr::Or(nextExpr, BoolExpr::Var(problem.state0Symbols[state]));
    }
    problem.transitions0.emplace_back(
        problem.state0Symbols[state], BoolExpr::simplify(nextExpr));
  }

  // Classic bug PDR shape: 0 -> 1 -> ... -> bad, so the first bad state appears
  // exactly at badDepth transitions.
  finishOneHotPdrProblem(problem, badDepth);
  return problem;
}


KInductionProblem buildDocumentedBooleanPdrCounterexampleProblem() {
  KInductionProblem problem;
  problem.description = "documented Boolean PDR counterexample miter";
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"q_miter"};
  problem.inputSymbols = {4};
  problem.state0Symbols = {2};
  problem.state1Symbols = {3};
  problem.allSymbols = {2, 3, 4};
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.observedOutputExprs0 = {BoolExpr::Var(2)};
  problem.observedOutputExprs1 = {BoolExpr::Var(3)};
  problem.transitions0.emplace_back(2, BoolExpr::Not(BoolExpr::Var(2)));
  problem.transitions1.emplace_back(3, BoolExpr::And(BoolExpr::Var(3), BoolExpr::Var(4)));
  problem.property = makeEqualityExpr(BoolExpr::Var(2), BoolExpr::Var(3));
  problem.bad = BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(3));
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  return problem;
}

SNLDesignModeling::BitTerms collectBitTerms(SNLBusTerm* bus) {
  SNLDesignModeling::BitTerms bits;
  for (auto* bit : bus->getBits()) {
    bits.push_back(bit);
  }
  return bits;
}

SNLDesign* createInvModel(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("INV"));
  auto* input =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  SNLDesignModeling::addCombinatorialArcs({input}, {output});
  SNLDesignModeling::setTruthTable(model, SNLTruthTable::Inv());
  return model;
}

SNLDesign* createBufModelWithName(NLLibrary* library, const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* input =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  SNLDesignModeling::addCombinatorialArcs({input}, {output});
  SNLDesignModeling::setTruthTable(
      model, SNLTruthTable(1, 0b10, SNLTruthTable::fullDependencies(1)));
  return model;
}

SNLDesign* createBufModel(NLLibrary* library) {
  return createBufModelWithName(library, "BUF");
}

SNLDesign* createAnd2Model(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("AND2"));
  auto* input0 =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  auto* input1 =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("B"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  SNLDesignModeling::addCombinatorialArcs({input0, input1}, {output});
  SNLDesignModeling::setTruthTable(
      model,
      SNLTruthTable(2, 0b1000, SNLTruthTable::fullDependencies(2)));
  return model;
}

SNLDesign* createOr2Model(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("OR2"));
  auto* input0 =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  auto* input1 =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("B"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  SNLDesignModeling::addCombinatorialArcs({input0, input1}, {output});
  SNLDesignModeling::setTruthTable(
      model,
      SNLTruthTable(
          2,
          SNLTruthTable::GenericType::OR,
          SNLTruthTable::fullDependencies(2)));
  return model;
}

SNLDesign* createOpaqueLeafModel(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("OPAQUE"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  return model;
}

SNLDesign* createSinglePortMemoryModel(
    NLLibrary* library,
    const std::string& name,
    bool withReset = false) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CLK"));
  auto* reset = withReset
      ? SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("RST"))
      : nullptr;
  auto* chipEnable =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CE"));
  auto* writeEnable =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("WE"));
  auto* address =
      SNLBusTerm::create(model, SNLTerm::Direction::Input, 1, 0, NLName("ADDR"));
  auto* writeData =
      SNLBusTerm::create(model, SNLTerm::Direction::Input, 3, 0, NLName("WDATA"));
  auto* writeMask =
      SNLBusTerm::create(model, SNLTerm::Direction::Input, 3, 0, NLName("WMASK"));
  auto* readData =
      SNLBusTerm::create(model, SNLTerm::Direction::Output, 3, 0, NLName("RDATA"));

  SNLDesignModeling::BitTerms readDataBits;
  SNLDesignModeling::BitTerms readAddressBits;
  SNLDesignModeling::BitTerms writeDataBits;
  SNLDesignModeling::BitTerms writeMaskBits;
  for (int bit = 0; bit <= 3; ++bit) {
    readDataBits.push_back(readData->getBit(bit));
    writeDataBits.push_back(writeData->getBit(bit));
    writeMaskBits.push_back(writeMask->getBit(bit));
    if (bit <= 1) {
      readAddressBits.push_back(address->getBit(bit));
    }
  }
  SNLDesignModeling::addClockToOutputsArcs(clock, readDataBits);
  SNLDesignModeling::BitTerms clockInputs = {
      address->getBit(0),
      address->getBit(1),
      writeData->getBit(0),
      writeData->getBit(1),
      writeData->getBit(2),
      writeData->getBit(3),
      writeMask->getBit(0),
      writeMask->getBit(1),
      writeMask->getBit(2),
      writeMask->getBit(3),
      chipEnable,
      writeEnable};
  if (reset != nullptr) {
    clockInputs.push_back(reset);
  }
  SNLDesignModeling::addInputsToClockArcs(clockInputs, clock);
  SNLDesignModeling::addCombinatorialArcs(readAddressBits, readDataBits);

  SNLDesignModeling::MemoryInterface interface;
  interface.width = 4;
  interface.depth = 4;
  interface.abits = 2;
  interface.clock = clock;
  if (reset != nullptr) {
    interface.resetMode = SNLDesignModeling::MemoryResetMode::AsyncHigh;
    interface.reset = reset;
  }
  interface.readPorts.push_back(
      {.address = {address->getBit(0), address->getBit(1)},
       .data = {readData->getBit(0),
                readData->getBit(1),
                readData->getBit(2),
                readData->getBit(3)}});
  interface.writePorts.push_back(
      {.address = {address->getBit(0), address->getBit(1)},
       .data = {writeData->getBit(0),
                writeData->getBit(1),
                writeData->getBit(2),
                writeData->getBit(3)},
       .mask = {writeMask->getBit(0),
                writeMask->getBit(1),
                writeMask->getBit(2),
                writeMask->getBit(3)},
       .enables = {chipEnable, writeEnable}});
  SNLDesignModeling::setMemoryInterface(model, interface);
  return model;
}

SNLDesign* createSinglePortMemoryTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* memoryModel,
    std::optional<int> floatingWriteDataBit = std::nullopt,
    bool floatingReset = false,
    SNLDesign* opaqueWriteDataModel = nullptr,
    bool undrivenWriteEnable = false) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topChipEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("ce"));
  auto* topWriteEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("we"));
  auto* modelReset = memoryModel->getScalarTerm(NLName("RST"));
  auto* topReset = modelReset == nullptr || floatingReset
      ? nullptr
      : SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"));
  auto* topAddress =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 1, 0, NLName("addr"));
  auto* topWriteData =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 3, 0, NLName("wdata"));
  auto* topWriteMask =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 3, 0, NLName("wmask"));
  auto* topOut =
      SNLBusTerm::create(top, SNLTerm::Direction::Output, 3, 0, NLName("out"));

  auto* memory = SNLInstance::create(top, memoryModel, NLName("mem0"));
  auto* opaqueWriteData = opaqueWriteDataModel == nullptr
      ? nullptr
      : SNLInstance::create(
            top, opaqueWriteDataModel, NLName("opaque_wdata"));
  auto* clockNet = SNLScalarNet::create(top, NLName("clk_net"));
  auto* chipEnableNet = SNLScalarNet::create(top, NLName("ce_net"));
  auto* writeEnableNet = SNLScalarNet::create(top, NLName("we_net"));
  auto* resetNet = modelReset == nullptr
      ? nullptr
      : SNLScalarNet::create(top, NLName("rst_net"));
  auto* addressNet = SNLBusNet::create(top, 1, 0, NLName("addr_net"));
  auto* writeDataNet = SNLBusNet::create(top, 3, 0, NLName("wdata_net"));
  auto* writeMaskNet = SNLBusNet::create(top, 3, 0, NLName("wmask_net"));
  auto* outNet = SNLBusNet::create(top, 3, 0, NLName("out_net"));

  topClock->setNet(clockNet);
  topChipEnable->setNet(chipEnableNet);
  if (!undrivenWriteEnable) {
    topWriteEnable->setNet(writeEnableNet);
  }
  if (topReset != nullptr) {
    topReset->setNet(resetNet);
  }
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("CLK")))->setNet(clockNet);
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("CE")))->setNet(chipEnableNet);
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("WE")))->setNet(writeEnableNet);
  if (modelReset != nullptr) {
    memory->getInstTerm(modelReset)->setNet(resetNet);
  }

  auto* modelAddress = memoryModel->getBusTerm(NLName("ADDR"));
  auto* modelWriteData = memoryModel->getBusTerm(NLName("WDATA"));
  auto* modelWriteMask = memoryModel->getBusTerm(NLName("WMASK"));
  auto* modelReadData = memoryModel->getBusTerm(NLName("RDATA"));
  auto* opaqueWriteDataNet = opaqueWriteData == nullptr
      ? nullptr
      : SNLScalarNet::create(top, NLName("opaque_wdata_net"));
  for (int bit = 0; bit <= 1; ++bit) {
    topAddress->getBit(bit)->setNet(addressNet->getBit(bit));
    memory->getInstTerm(modelAddress->getBit(bit))->setNet(addressNet->getBit(bit));
  }
  for (int bit = 0; bit <= 3; ++bit) {
    if (opaqueWriteData != nullptr && bit == 0) {
      topWriteData->getBit(bit)->setNet(writeDataNet->getBit(bit));
      opaqueWriteData
          ->getInstTerm(opaqueWriteDataModel->getScalarTerm(NLName("A")))
          ->setNet(writeDataNet->getBit(bit));
      opaqueWriteData
          ->getInstTerm(opaqueWriteDataModel->getScalarTerm(NLName("Y")))
          ->setNet(opaqueWriteDataNet);
      memory->getInstTerm(modelWriteData->getBit(bit))
          ->setNet(opaqueWriteDataNet);
    } else if (
        floatingWriteDataBit.has_value() && bit == *floatingWriteDataBit) {
      auto* floatingWriteDataNet = SNLScalarNet::create(
          top, NLName("floating_wdata" + std::to_string(bit) + "_net"));
      memory->getInstTerm(modelWriteData->getBit(bit))->setNet(floatingWriteDataNet);
    } else {
      topWriteData->getBit(bit)->setNet(writeDataNet->getBit(bit));
      memory->getInstTerm(modelWriteData->getBit(bit))->setNet(writeDataNet->getBit(bit));
    }
    topWriteMask->getBit(bit)->setNet(writeMaskNet->getBit(bit));
    topOut->getBit(bit)->setNet(outNet->getBit(bit));
    memory->getInstTerm(modelWriteMask->getBit(bit))->setNet(writeMaskNet->getBit(bit));
    memory->getInstTerm(modelReadData->getBit(bit))->setNet(outNet->getBit(bit));
  }

  return top;
}

std::filesystem::path repoRootForSecTests() {
  if (const char* prefix = std::getenv("TEST_DATA_PREFIX");
      prefix != nullptr) {
    return std::filesystem::path(prefix);
  }
  return std::filesystem::path(__FILE__).parent_path().parent_path().parent_path();
}

struct Cva6SourceContextForSecTests {
  std::filesystem::path cva6RepoDir;
  std::filesystem::path hpdcacheDir;
  std::string targetCfg;
};

std::optional<Cva6SourceContextForSecTests> resolveCva6SourceContextForSecTests() {
  const char* cva6RepoDirEnv = std::getenv("CVA6_REPO_DIR");
  const char* hpdcacheDirEnv = std::getenv("HPDCACHE_DIR");
  const char* targetCfgEnv = std::getenv("TARGET_CFG");

  std::filesystem::path cva6RepoDir;
  if (cva6RepoDirEnv != nullptr && *cva6RepoDirEnv != '\0') {
    cva6RepoDir = cva6RepoDirEnv;
  } else {
    const auto fallbackRepoDir = std::filesystem::path("/Users/noamcohen/dev/CVA6/cva6");
    if (std::filesystem::exists(fallbackRepoDir)) {
      cva6RepoDir = fallbackRepoDir;
    }
  }
  if (cva6RepoDir.empty() || !std::filesystem::exists(cva6RepoDir)) {
    return std::nullopt;
  }

  std::filesystem::path hpdcacheDir;
  if (hpdcacheDirEnv != nullptr && *hpdcacheDirEnv != '\0') {
    hpdcacheDir = hpdcacheDirEnv;
  } else {
    const auto fallbackHpdcacheDir =
        cva6RepoDir / "core" / "cache_subsystem" / "hpdcache";
    if (std::filesystem::exists(fallbackHpdcacheDir)) {
      hpdcacheDir = fallbackHpdcacheDir;
    }
  }
  if (hpdcacheDir.empty() || !std::filesystem::exists(hpdcacheDir)) {
    return std::nullopt;
  }

  std::string targetCfg = "cv64a6_imafdc_sv39";
  if (targetCfgEnv != nullptr && *targetCfgEnv != '\0') {
    targetCfg = targetCfgEnv;
  }

  return Cva6SourceContextForSecTests{
      std::move(cva6RepoDir), std::move(hpdcacheDir), std::move(targetCfg)};
}

std::string substituteCva6FlistVariablesForSecTests(
    std::string text,
    const Cva6SourceContextForSecTests& context) {
  const std::array<std::pair<std::string_view, std::string>, 3> substitutions{{
      {"${CVA6_REPO_DIR}", context.cva6RepoDir.string()},
      {"${HPDCACHE_DIR}", context.hpdcacheDir.string()},
      {"${TARGET_CFG}", context.targetCfg},
  }};

  for (const auto& [needle, replacement] : substitutions) {
    size_t pos = 0;
    while ((pos = text.find(needle, pos)) != std::string::npos) {
      text.replace(pos, needle.size(), replacement);
      pos += replacement.size();
    }
  }
  return text;
}

void collectExpandedSlangArgsFromCommandFileForSecTests(
    const std::filesystem::path& commandFile,
    const Cva6SourceContextForSecTests& context,
    std::unordered_set<std::string>& visitedFiles,
    std::vector<std::string>& args) {
  const auto normalizedPath = std::filesystem::weakly_canonical(commandFile);
  if (!visitedFiles.insert(normalizedPath.string()).second) {
    return;
  }

  std::ifstream input(normalizedPath);
  ASSERT_TRUE(input.good()) << "Failed to read command file: " << normalizedPath.string();

  std::string line;
  while (std::getline(input, line)) {
    line = substituteCva6FlistVariablesForSecTests(line, context);
    const auto commentPos = line.find("//");
    if (commentPos != std::string::npos) {
      line.erase(commentPos);
    }
    const auto first = line.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
      continue;
    }
    const auto last = line.find_last_not_of(" \t\r\n");
    line = line.substr(first, last - first + 1);
    if (line.empty()) {
      continue;
    }

    if (line.rfind("-F ", 0) == 0 || line.rfind("-f ", 0) == 0) {
      const auto nestedPath = normalizedPath.parent_path() / line.substr(3);
      collectExpandedSlangArgsFromCommandFileForSecTests(
          nestedPath, context, visitedFiles, args);
      continue;
    }
    args.push_back(std::move(line));
  }
}

SNLSVConstructor::Paths buildExpandedCva6SlangArgsForSecTests(
    const Cva6SourceContextForSecTests& context,
    const std::string& topName,
    const std::vector<std::filesystem::path>& extraSources = {}) {
  const auto flistPath = context.cva6RepoDir / "core" / "Flist.cva6";
  std::unordered_set<std::string> visitedFiles;
  std::vector<std::string> args;
  collectExpandedSlangArgsFromCommandFileForSecTests(
      flistPath, context, visitedFiles, args);
  for (const auto& extraSource : extraSources) {
    args.push_back(extraSource.string());
  }
  args.push_back("--top");
  args.push_back(topName);

  SNLSVConstructor::Paths paths;
  paths.reserve(args.size());
  for (const auto& arg : args) {
    paths.emplace_back(arg);
  }
  return paths;
}

SNLDesign* loadLibertyMemoryModel(
    NLLibrary* primitivesLibrary,
    const std::string& libertyFileName,
    const std::string& cellName) {
  SNLLibertyConstructor constructor(primitivesLibrary);
  constructor.construct(
      repoRootForSecTests() / "examples" / "tinyrocket" / libertyFileName);
  auto* model = primitivesLibrary->getSNLDesign(NLName(cellName));
  if (model == nullptr) {
    throw std::runtime_error("Failed to load Liberty memory model `" + cellName + "`");
  }
  return model;
}

SNLDesign* loadSystemVerilogTopFromSource(
    NLLibrary* designLibrary,
    const std::string& moduleName,
    const std::string& sourceText) {
  const auto svDir =
      std::filesystem::temp_directory_path() / ("sec_sv_" + moduleName);
  std::filesystem::remove_all(svDir);
  std::filesystem::create_directories(svDir);

  const auto svPath = svDir / (moduleName + ".sv");
  std::ofstream svFile(svPath);
  if (!svFile.good()) {
    throw std::runtime_error(
        "Failed to create temporary SystemVerilog source `" +
        svPath.string() + "`");
  }
  svFile << sourceText;
  svFile.close();

  SNLSVConstructor constructor(designLibrary);
  constructor.construct(svPath);
  auto* top = designLibrary->getSNLDesign(NLName(moduleName));
  if (top == nullptr) {
    throw std::runtime_error(
        "Failed to construct SystemVerilog top `" + moduleName + "`");
  }
  return top;
}

SNLDesign* loadSystemVerilogTopFromPaths(
    NLLibrary* designLibrary,
    const std::string& moduleName,
    const SNLSVConstructor::Paths& paths) {
  SNLSVConstructor constructor(designLibrary);
  constructor.construct(paths);
  auto* top = designLibrary->getSNLDesign(NLName(moduleName));
  if (top == nullptr) {
    throw std::runtime_error(
        "Failed to construct SystemVerilog top `" + moduleName + "`");
  }
  return top;
}

SNLDesign* loadRealCva6PerfCountersTargetConfigTopForSecTests(
    NLLibrary* designLibrary,
    const Cva6SourceContextForSecTests& context,
    const std::string& moduleName) {
  const auto svDir = std::filesystem::temp_directory_path() / moduleName;
  std::filesystem::remove_all(svDir);
  std::filesystem::create_directories(svDir);
  const auto wrapperPath = svDir / (moduleName + ".sv");
  std::ofstream wrapperFile(wrapperPath);
  if (!wrapperFile.good()) {
    throw std::runtime_error(
        "Failed to create SEC CVA6 wrapper `" + wrapperPath.string() + "`");
  }
  wrapperFile
      << R"(module )"
      << moduleName
      << R"(
  import ariane_pkg::*;
  import cva6_config_pkg::*;
#(
  parameter config_pkg::cva6_cfg_t CVA6Cfg =
      build_config_pkg::build_config(cva6_cfg)
) ();
  localparam type branchpredict_sbe_t = struct packed {
    cf_t                     cf;
    logic [CVA6Cfg.VLEN-1:0] predict_address;
  };

  localparam type exception_t = struct packed {
    logic [CVA6Cfg.XLEN-1:0]  cause;
    logic [CVA6Cfg.XLEN-1:0]  tval;
    logic [CVA6Cfg.GPLEN-1:0] tval2;
    logic [31:0]              tinst;
    logic                     gva;
    logic                     valid;
  };

  localparam type bp_resolve_t = struct packed {
    logic                    valid;
    logic [CVA6Cfg.VLEN-1:0] pc;
    logic [CVA6Cfg.VLEN-1:0] target_address;
    logic                    is_mispredict;
    logic                    is_taken;
    cf_t                     cf_type;
  };

  localparam type icache_dreq_t = struct packed {
    logic                    req;
    logic                    kill_s1;
    logic                    kill_s2;
    logic                    spec;
    logic [CVA6Cfg.VLEN-1:0] vaddr;
  };

  localparam type cbo_t = logic [7:0];

  localparam type dcache_req_i_t = struct packed {
    logic [CVA6Cfg.DCACHE_INDEX_WIDTH-1:0] address_index;
    logic [CVA6Cfg.DCACHE_TAG_WIDTH-1:0]   address_tag;
    logic [CVA6Cfg.XLEN-1:0]               data_wdata;
    logic [CVA6Cfg.DCACHE_USER_WIDTH-1:0]  data_wuser;
    logic                                  data_req;
    logic                                  data_we;
    logic [(CVA6Cfg.XLEN/8)-1:0]           data_be;
    logic [1:0]                            data_size;
    logic [CVA6Cfg.DcacheIdWidth-1:0]      data_id;
    logic                                  kill_req;
    logic                                  tag_valid;
    cbo_t                                  cbo_op;
  };

  localparam type scoreboard_entry_t = struct packed {
    logic [CVA6Cfg.VLEN-1:0]              pc;
    logic [CVA6Cfg.TRANS_ID_BITS-1:0]     trans_id;
    fu_t                                  fu;
    fu_op                                 op;
    logic [REG_ADDR_SIZE-1:0]             rs1;
    logic [REG_ADDR_SIZE-1:0]             rs2;
    logic [REG_ADDR_SIZE-1:0]             rd;
    logic [CVA6Cfg.XLEN-1:0]              result;
    logic                                 valid;
    logic                                 use_imm;
    logic                                 use_zimm;
    logic                                 use_pc;
    exception_t                           ex;
    branchpredict_sbe_t                   bp;
    logic                                 is_compressed;
    logic                                 is_macro_instr;
    logic                                 is_last_macro_instr;
    logic                                 is_double_rd_macro_instr;
    logic                                 vfp;
    logic                                 is_zcmt;
  };

  logic clk_i;
  logic rst_ni;
  logic debug_mode_i;
  logic [11:0] addr_i;
  logic we_i;
  logic [CVA6Cfg.XLEN-1:0] data_i;
  logic [CVA6Cfg.XLEN-1:0] data_o;
  scoreboard_entry_t [CVA6Cfg.NrCommitPorts-1:0] commit_instr_i;
  logic [CVA6Cfg.NrCommitPorts-1:0] commit_ack_i;
  logic l1_icache_miss_i;
  logic l1_dcache_miss_i;
  logic itlb_miss_i;
  logic dtlb_miss_i;
  logic sb_full_i;
  logic if_empty_i;
  exception_t ex_i;
  logic eret_i;
  bp_resolve_t resolved_branch_i;
  exception_t branch_exceptions_i;
  icache_dreq_t l1_icache_access_i;
  dcache_req_i_t [2:0] l1_dcache_access_i;
  logic [2:0][CVA6Cfg.DCACHE_SET_ASSOC-1:0] miss_vld_bits_i;
  logic i_tlb_flush_i;
  logic stall_issue_i;
  logic [31:0] mcountinhibit_i;

  assign clk_i = 1'b0;
  assign rst_ni = 1'b1;
  assign debug_mode_i = 1'b0;
  assign addr_i = '0;
  assign we_i = 1'b0;
  assign data_i = '0;
  assign commit_instr_i = '0;
  assign commit_ack_i = '0;
  assign l1_icache_miss_i = 1'b0;
  assign l1_dcache_miss_i = 1'b0;
  assign itlb_miss_i = 1'b0;
  assign dtlb_miss_i = 1'b0;
  assign sb_full_i = 1'b0;
  assign if_empty_i = 1'b0;
  assign ex_i = '0;
  assign eret_i = 1'b0;
  assign resolved_branch_i = '0;
  assign branch_exceptions_i = '0;
  assign l1_icache_access_i = '0;
  assign l1_dcache_access_i = '0;
  assign miss_vld_bits_i = '0;
  assign i_tlb_flush_i = 1'b0;
  assign stall_issue_i = 1'b0;
  assign mcountinhibit_i = '0;

  perf_counters #(
    .CVA6Cfg(CVA6Cfg),
    .bp_resolve_t(bp_resolve_t),
    .dcache_req_i_t(dcache_req_i_t),
    .dcache_req_o_t(dcache_req_i_t),
    .exception_t(exception_t),
    .icache_dreq_t(icache_dreq_t),
    .scoreboard_entry_t(scoreboard_entry_t)
  ) dut (
    .clk_i(clk_i),
    .rst_ni(rst_ni),
    .debug_mode_i(debug_mode_i),
    .addr_i(addr_i),
    .we_i(we_i),
    .data_i(data_i),
    .data_o(data_o),
    .commit_instr_i(commit_instr_i),
    .commit_ack_i(commit_ack_i),
    .l1_icache_miss_i(l1_icache_miss_i),
    .l1_dcache_miss_i(l1_dcache_miss_i),
    .itlb_miss_i(itlb_miss_i),
    .dtlb_miss_i(dtlb_miss_i),
    .sb_full_i(sb_full_i),
    .if_empty_i(if_empty_i),
    .ex_i(ex_i),
    .eret_i(eret_i),
    .resolved_branch_i(resolved_branch_i),
    .branch_exceptions_i(branch_exceptions_i),
    .l1_icache_access_i(l1_icache_access_i),
    .l1_dcache_access_i(l1_dcache_access_i),
    .miss_vld_bits_i(miss_vld_bits_i),
    .i_tlb_flush_i(i_tlb_flush_i),
    .stall_issue_i(stall_issue_i),
    .mcountinhibit_i(mcountinhibit_i)
  );
endmodule
)";
  wrapperFile.close();

  const auto args = buildExpandedCva6SlangArgsForSecTests(
      context, moduleName, {wrapperPath});
  return loadSystemVerilogTopFromPaths(designLibrary, moduleName, args);
}

SNLDesign* createMirroredInstanceTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* model) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* instance = SNLInstance::create(top, model, NLName("mem0"));

  for (auto* scalarTerm : model->getScalarTerms()) {
    auto* topTerm = SNLScalarTerm::create(
        top, scalarTerm->getDirection(), scalarTerm->getName());
    auto* net = SNLScalarNet::create(
        top, NLName(scalarTerm->getName().getString() + "_net"));
    topTerm->setNet(net);
    instance->getInstTerm(scalarTerm)->setNet(net);
  }

  for (auto* busTerm : model->getBusTerms()) {
    auto* topTerm = SNLBusTerm::create(
        top,
        busTerm->getDirection(),
        busTerm->getMSB(),
        busTerm->getLSB(),
        busTerm->getName());
    auto* net = SNLBusNet::create(
        top,
        busTerm->getMSB(),
        busTerm->getLSB(),
        NLName(busTerm->getName().getString() + "_net"));
    for (int bit = busTerm->getLSB(); bit <= busTerm->getMSB(); ++bit) {
      topTerm->getBit(bit)->setNet(net->getBit(bit));
      instance->getInstTerm(busTerm->getBit(bit))->setNet(net->getBit(bit));
    }
  }

  return top;
}

SNLDesign* createDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    bool invertData,
    bool invertOutput,
    const std::string& inputName,
    const std::string& outputName,
    const std::string& ffName) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName(inputName));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName(outputName));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName(ffName));
  SNLInstance* dataInv = nullptr;
  SNLInstance* outputInv = nullptr;
  if (invertData) {
    dataInv = SNLInstance::create(top, invModel, NLName("inv_data"));
  }
  if (invertOutput) {
    outputInv = SNLInstance::create(top, invModel, NLName("inv_out"));
  }

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netData = SNLScalarNet::create(top, NLName("net_data"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);

  if (invertData) {
    dataInv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netIn);
    dataInv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netData);
  }

  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(invertData ? netData : netIn);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  if (invertOutput) {
    topOut->setNet(netOut);
    outputInv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netQ);
    outputInv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netOut);
  } else {
    topOut->setNet(netQ);
  }

  return top;
}

SNLDesign* createOpaqueBoundaryTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* opaqueModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* opaque = SNLInstance::create(top, opaqueModel, NLName("opaque0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topGood->setNet(netIn);
  topOut->setNet(netOut);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("A")))->setNet(netIn);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("Y")))->setNet(netOut);

  return top;
}

SNLDesign* createOpaqueIndependentOutputTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* opaqueModel,
    SNLDesign* muxModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));
  auto* opaque = SNLInstance::create(top, opaqueModel, NLName("opaque0"));
  auto* mux = SNLInstance::create(top, muxModel, NLName("mux0"));

  auto* inputNet = SNLScalarNet::create(top, NLName("input_net"));
  auto* opaqueNet = SNLScalarNet::create(top, NLName("opaque_net"));
  auto* goodNet = SNLScalarNet::create(top, NLName("good_net"));
  auto* badNet = SNLScalarNet::create(top, NLName("bad_net"));
  topIn->setNet(inputNet);
  topGood->setNet(goodNet);
  topBad->setNet(badNet);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("A")))
      ->setNet(inputNet);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("Y")))
      ->setNet(opaqueNet);
  mux->getInstTerm(NLDB0::getMux2InputA(muxModel)->getBit(0))
      ->setNet(opaqueNet);
  mux->getInstTerm(NLDB0::getMux2InputA(muxModel)->getBit(1))
      ->setNet(inputNet);
  mux->getInstTerm(NLDB0::getMux2InputB(muxModel)->getBit(0))
      ->setNet(inputNet);
  mux->getInstTerm(NLDB0::getMux2InputB(muxModel)->getBit(1))
      ->setNet(inputNet);
  mux->getInstTerm(NLDB0::getMux2Select(muxModel))->setNet(inputNet);
  mux->getInstTerm(NLDB0::getMux2Output(muxModel)->getBit(0))->setNet(badNet);
  mux->getInstTerm(NLDB0::getMux2Output(muxModel)->getBit(1))->setNet(goodNet);
  return top;
}

SNLDesign* createLateOpaqueSequentialDependencyTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* opaqueModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad0 =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad0"));
  auto* topBad1 =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad1"));

  auto* opaque = SNLInstance::create(top, opaqueModel, NLName("opaque0"));
  auto* ff0 = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* ff1 = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff1"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOpaque = SNLScalarNet::create(top, NLName("net_opaque"));
  auto* netQ0 = SNLScalarNet::create(top, NLName("net_q0"));
  auto* netQ1 = SNLScalarNet::create(top, NLName("net_q1"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad0->setNet(netQ0);
  topBad1->setNet(netQ1);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("A")))->setNet(netIn);
  opaque->getInstTerm(opaqueModel->getScalarTerm(NLName("Y")))->setNet(netOpaque);
  ff0->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff0->getInstTerm(NLDB0::getDFFData())->setNet(netOpaque);
  ff0->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ0);
  ff1->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff1->getInstTerm(NLDB0::getDFFData())->setNet(netQ0);
  ff1->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ1);

  return top;
}

SNLDesign* createUnobservedOpaqueClockStateChainTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* opaqueClockModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));

  auto* opaque =
      SNLInstance::create(top, opaqueClockModel, NLName("opaque_clock"));
  auto* ff0 = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* ff1 = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff1"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOpaqueClock =
      SNLScalarNet::create(top, NLName("net_opaque_clock"));
  auto* netQ0 = SNLScalarNet::create(top, NLName("net_q0"));
  auto* netQ1 = SNLScalarNet::create(top, NLName("net_q1"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  opaque->getInstTerm(opaqueClockModel->getScalarTerm(NLName("CK")))
      ->setNet(netClock);
  opaque->getInstTerm(opaqueClockModel->getScalarTerm(NLName("Q")))
      ->setNet(netOpaqueClock);
  ff0->getInstTerm(NLDB0::getDFFClock())->setNet(netOpaqueClock);
  ff0->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff0->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ0);
  ff1->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff1->getInstTerm(NLDB0::getDFFData())->setNet(netQ0);
  ff1->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ1);

  return top;
}

SNLDesign* createDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    bool invertData,
    bool invertOutput,
    const std::string& ffName = "ff0") {
  return createDffTop(
      library, name, invModel, invertData, invertOutput, "in", "out", ffName);
}

SNLDesign* createNamedOutputDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    const std::string& outputName) {
  return createDffTop(
      library, name, invModel, false, false, "in", outputName, "ff0");
}

SNLDesign* createNamedInputDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    const std::string& inputName) {
  return createDffTop(
      library, name, invModel, false, false, inputName, "out", "ff0");
}

SNLDesign* createExtraOutputDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));
  auto* topExtra =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_extra"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* extraInv = SNLInstance::create(top, invModel, NLName("inv_extra"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  auto* netExtra = SNLScalarNet::create(top, NLName("net_extra"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netQ);
  topExtra->setNet(netExtra);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  extraInv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netQ);
  extraInv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netExtra);

  return top;
}

SNLDesign* createExtraInputDffTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topExtra =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in_extra"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netExtra = SNLScalarNet::create(top, NLName("net_extra"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topExtra->setNet(netExtra);
  topClock->setNet(netClock);
  topOut->setNet(netQ);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}


SNLDesign* createBootstrapPipelineTopWithStages(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    SNLDesign* andModel,
    size_t stages) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topReset =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* resetInv = SNLInstance::create(top, invModel, NLName("reset_inv"));
  std::vector<SNLInstance*> gates;
  std::vector<SNLInstance*> flops;
  gates.reserve(stages);
  flops.reserve(stages);
  for (size_t i = 0; i < stages; ++i) {
    gates.push_back(
        SNLInstance::create(top, andModel, NLName("gate" + std::to_string(i))));
    flops.push_back(
        SNLInstance::create(top, NLDB0::getDFF(), NLName("ff" + std::to_string(i))));
  }

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netReset = SNLScalarNet::create(top, NLName("net_rst"));
  auto* netResetN = SNLScalarNet::create(top, NLName("net_rst_n"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  std::vector<SNLScalarNet*> dataNets;
  std::vector<SNLScalarNet*> stateNets;
  dataNets.reserve(stages);
  stateNets.reserve(stages);
  for (size_t i = 0; i < stages; ++i) {
    dataNets.push_back(
        SNLScalarNet::create(top, NLName("net_d" + std::to_string(i))));
    stateNets.push_back(
        SNLScalarNet::create(top, NLName("net_q" + std::to_string(i))));
  }

  topIn->setNet(netIn);
  topReset->setNet(netReset);
  topClock->setNet(netClock);
  topOut->setNet(stateNets.front());

  resetInv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netReset);
  resetInv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netResetN);

  for (size_t i = 0; i < stages; ++i) {
    gates[i]->getInstTerm(andModel->getScalarTerm(NLName("A")))->setNet(
        i + 1 == stages ? netIn : stateNets[i + 1]);
    gates[i]->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(netResetN);
    gates[i]->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(dataNets[i]);
  }

  for (auto* ff : flops) {
    ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  }
  for (size_t i = 0; i < stages; ++i) {
    flops[i]->getInstTerm(NLDB0::getDFFData())->setNet(dataNets[i]);
    flops[i]->getInstTerm(NLDB0::getDFFOutput())->setNet(stateNets[i]);
  }

  return top;
}

SNLDesignModeling::BooleanExpression makeSequentialTermExpression(
    SNLBitTerm* term) {
  SNLDesignModeling::BooleanExpression expression;
  expression.root = expression.addTerm(term);
  return expression;
}

SNLDesignModeling::BooleanExpression makeSequentialStateExpression(
    size_t stateIndex,
    bool complemented = false) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  SNLDesignModeling::BooleanExpression expression;
  auto root = expression.addState(stateIndex);
  if (complemented) {
    root = expression.addOperation(Operator::Not, {root});
  }
  expression.root = root;
  return expression;
}

void setSingleStateSequentialModel(
    SNLDesign* design,
    SNLBitTerm* clock,
    SNLBitTerm* data,
    const std::vector<std::pair<SNLBitTerm*, bool>>& outputs,
    SNLBitTerm* clear = nullptr,
    SNLBitTerm* preset = nullptr,
    SNLDesignModeling::SequentialState::ClearPresetValue clearPresetValue =
        SNLDesignModeling::SequentialState::ClearPresetValue::One) {
  SNLDesignModeling::SequentialModel model;
  model.clockedOn = makeSequentialTermExpression(clock);
  SNLDesignModeling::SequentialState state;
  state.nextState = makeSequentialTermExpression(data);
  if (clear != nullptr) {
    state.clear = makeSequentialTermExpression(clear);
  }
  if (preset != nullptr) {
    state.preset = makeSequentialTermExpression(preset);
  }
  state.clearPresetValue = clearPresetValue;
  model.states.push_back(std::move(state));
  for (const auto& [output, complemented] : outputs) {
    model.outputs.push_back(
        {output, makeSequentialStateExpression(0, complemented)});
  }
  SNLDesignModeling::setSequentialModel(design, model);
}


// Transparent latch primitive with pins G (enable), D and Q. `transparentLow`
// gives it the inverted enable of an integrated clock-gate latch.
SNLDesign* createLatchModel(
    NLLibrary* library, const std::string& name, bool transparentLow,
    bool withClear = false, bool withComplement = false) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* enable =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("G"));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  // Optional complement output `QN`: the state inverted.
  SNLScalarTerm* complement = withComplement
      ? SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("QN"))
      : nullptr;
  // Optional active-high clear pin `R`.
  SNLScalarTerm* clear = withClear
      ? SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("R"))
      : nullptr;
  if (clear != nullptr) {
    SNLDesignModeling::addInputsToClockArcs({data, clear}, enable);
  } else {
    SNLDesignModeling::addInputsToClockArcs({data}, enable);
  }
  if (complement != nullptr) {
    SNLDesignModeling::addClockToOutputsArcs(enable, {output, complement});
  } else {
    SNLDesignModeling::addClockToOutputsArcs(enable, {output});
  }
  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.kind = SNLDesignModeling::SequentialModel::Kind::Latch;
  SNLDesignModeling::BooleanExpression enableExpression;
  auto root = enableExpression.addTerm(enable);
  if (transparentLow) {
    root = enableExpression.addOperation(Operator::Not, {root});
  }
  enableExpression.root = root;
  sequentialModel.clockedOn = enableExpression;
  SNLDesignModeling::SequentialState state;
  state.nextState = makeSequentialTermExpression(data);
  if (clear != nullptr) {
    state.clear = makeSequentialTermExpression(clear);
  }
  sequentialModel.states.push_back(std::move(state));
  sequentialModel.outputs.push_back({output, makeSequentialStateExpression(0)});
  if (complement != nullptr) {
    sequentialModel.outputs.push_back(
        {complement, makeSequentialStateExpression(0, /*complemented=*/true)});
  }
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

// Integrated clock gate: a transparent-low latch samples `en` while the clock
// is low and an AND gates the flop clock, so the flop updates only when the
// enable was one. `cascade` adds a second latch in series behind the first.
SNLDesign* createClockGateTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel,
    SNLDesign* and2Model,
    bool cascade = false,
    bool clearFromInput = false,
    bool clearUnconnected = false) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netLatch = SNLScalarNet::create(top, NLName("net_lq"));
  auto* netGated = SNLScalarNet::create(top, NLName("net_gclk"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  topClock->setNet(netClock);
  topEnable->setNet(netEnable);
  topData->setNet(netData);
  topOut->setNet(netQ);

  auto* g = latchModel->getScalarTerm(NLName("G"));
  auto* d = latchModel->getScalarTerm(NLName("D"));
  auto* q = latchModel->getScalarTerm(NLName("Q"));
  auto* latch = SNLInstance::create(top, latchModel, NLName("clock_gate_latch"));
  latch->getInstTerm(g)->setNet(netClock);
  latch->getInstTerm(d)->setNet(netEnable);
  // A latch clear pin is driven by a top input, tied inactive, or left
  // without a net as a netlist writer leaves an unconnected pin.
  if (auto* r = latchModel->getScalarTerm(NLName("R")); r && !clearUnconnected) {
    auto* netClear = SNLScalarNet::create(top, NLName("net_rst"));
    if (clearFromInput) {
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"))
          ->setNet(netClear);
    } else {
      netClear->setType(SNLNet::Type::Assign0);
    }
    latch->getInstTerm(r)->setNet(netClear);
  }
  SNLScalarNet* gateInput = netLatch;
  if (cascade) {
    auto* netFirst = SNLScalarNet::create(top, NLName("net_lq0"));
    latch->getInstTerm(q)->setNet(netFirst);
    auto* second = SNLInstance::create(top, latchModel, NLName("clock_gate_latch1"));
    second->getInstTerm(g)->setNet(netClock);
    second->getInstTerm(d)->setNet(netFirst);
    second->getInstTerm(q)->setNet(netLatch);
  } else {
    latch->getInstTerm(q)->setNet(netLatch);
  }
  if (auto* qn = latchModel->getScalarTerm(NLName("QN")); qn != nullptr) {
    auto* netLatchN = SNLScalarNet::create(top, NLName("net_lqn"));
    SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("lqn"))
        ->setNet(netLatchN);
    latch->getInstTerm(qn)->setNet(netLatchN);
  }
  auto* gate = SNLInstance::create(top, and2Model, NLName("clock_gate_and"));
  gate->getInstTerm(and2Model->getScalarTerm(NLName("A")))->setNet(netClock);
  gate->getInstTerm(and2Model->getScalarTerm(NLName("B")))->setNet(gateInput);
  gate->getInstTerm(and2Model->getScalarTerm(NLName("Y")))->setNet(netGated);
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff"));
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netGated);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  return top;
}

// A transparent-high latch in front of a positive-edge flop, both on `clk`.
SNLDesign* createLatchPipelineTop(
    NLLibrary* library, const std::string& name, SNLDesign* latchModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netLatch = SNLScalarNet::create(top, NLName("net_lq"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  topClock->setNet(netClock);
  topData->setNet(netData);
  topOut->setNet(netQ);
  auto* latch = SNLInstance::create(top, latchModel, NLName("stage_latch"));
  latch->getInstTerm(latchModel->getScalarTerm(NLName("G")))->setNet(netClock);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))->setNet(netData);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netLatch);
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff"));
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netLatch);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  return top;
}

// What the falling-edge flop of `createFallingEdgeReaderTop` reads: input `d`
// through a transparent-high latch, `d` itself, or `d` through another
// falling-edge flop.
enum class FallingEdgeSource { Latch, Wire, Flop };

// A falling-edge flop, built as a flop behind an inverted clock, reading `d`
// through `source` on the same clock. `risingReader` adds a positive-edge
// flop reading the same net. `complement` reads the inverted value: the latch
// output `QN`, or `d` behind an inverter for the other sources.
SNLDesign* createFallingEdgeReaderTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel,
    SNLDesign* invModel,
    FallingEdgeSource source,
    bool risingReader = false,
    bool complement = false) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netClockLow = SNLScalarNet::create(top, NLName("net_nclk"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  topClock->setNet(netClock);
  topData->setNet(netData);
  topOut->setNet(netQ);
  auto* inv = SNLInstance::create(top, invModel, NLName("clk_inv"));
  inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netClock);
  inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netClockLow);
  SNLScalarNet* netSource = netData;
  if (complement && source != FallingEdgeSource::Latch) {
    netSource = SNLScalarNet::create(top, NLName("net_nd"));
    auto* dataInv = SNLInstance::create(top, invModel, NLName("d_inv"));
    dataInv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netData);
    dataInv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netSource);
  }
  SNLScalarNet* netRead = netSource;
  if (source == FallingEdgeSource::Latch) {
    auto* netLatch = SNLScalarNet::create(top, NLName("net_lq"));
    netRead = netLatch;
    auto* latch = SNLInstance::create(top, latchModel, NLName("stage_latch"));
    latch->getInstTerm(latchModel->getScalarTerm(NLName("G")))->setNet(netClock);
    latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))->setNet(netData);
    latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netLatch);
    if (complement) {
      netRead = SNLScalarNet::create(top, NLName("net_lqn"));
      latch->getInstTerm(latchModel->getScalarTerm(NLName("QN")))->setNet(netRead);
    }
  } else if (source == FallingEdgeSource::Flop) {
    netRead = SNLScalarNet::create(top, NLName("net_fq"));
    auto* stage = SNLInstance::create(top, NLDB0::getDFF(), NLName("stage_ff"));
    stage->getInstTerm(NLDB0::getDFFClock())->setNet(netClockLow);
    stage->getInstTerm(NLDB0::getDFFData())->setNet(netSource);
    stage->getInstTerm(NLDB0::getDFFOutput())->setNet(netRead);
  }
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_neg"));
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClockLow);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netRead);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  if (risingReader) {
    auto* netPosQ = SNLScalarNet::create(top, NLName("net_qpos"));
    SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("qpos"))
        ->setNet(netPosQ);
    auto* posFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_pos"));
    posFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    posFlop->getInstTerm(NLDB0::getDFFData())->setNet(netRead);
    posFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netPosQ);
  }
  return top;
}

// A latch whose enable is a registered data signal, not a clock. The data is
// a flop on `clk`. `Cascade` feeds a second such latch from the first;
// `Loop` feeds the first latch's data from the second through an AND.
enum class DataLatchShape { Single, Cascade, Loop };

SNLDesign* createDataLatchTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel,
    SNLDesign* and2Model,
    DataLatchShape shape,
    bool clearFromInput = false,
    SNLDesign* invModel = nullptr,
    bool negedgeReader = false,
    SNLDesign* enableFlopModel = nullptr) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netFlopEnable = SNLScalarNet::create(top, NLName("net_fen"));
  auto* netFlopData = SNLScalarNet::create(top, NLName("net_fd"));
  auto* netFirst = SNLScalarNet::create(top, NLName("net_l1"));
  auto* netSecond = SNLScalarNet::create(top, NLName("net_l2"));
  auto* netLoop = SNLScalarNet::create(top, NLName("net_loop"));
  topClock->setNet(netClock);
  topEnable->setNet(netEnable);
  topData->setNet(netData);
  topOut->setNet(shape == DataLatchShape::Cascade ? netSecond : netFirst);

  if (enableFlopModel != nullptr) {
    // A flop with pins D, CK, Q and QN; QN reaches the top as `fenn`.
    auto* enableFlop =
        SNLInstance::create(top, enableFlopModel, NLName("ff_en"));
    enableFlop->getInstTerm(enableFlopModel->getScalarTerm(NLName("CK")))
        ->setNet(netClock);
    enableFlop->getInstTerm(enableFlopModel->getScalarTerm(NLName("D")))
        ->setNet(netEnable);
    enableFlop->getInstTerm(enableFlopModel->getScalarTerm(NLName("Q")))
        ->setNet(netFlopEnable);
    auto* netFlopEnableN = SNLScalarNet::create(top, NLName("net_fenn"));
    SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("fenn"))
        ->setNet(netFlopEnableN);
    enableFlop->getInstTerm(enableFlopModel->getScalarTerm(NLName("QN")))
        ->setNet(netFlopEnableN);
  } else {
    auto* enableFlop =
        SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_en"));
    enableFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    enableFlop->getInstTerm(NLDB0::getDFFData())->setNet(netEnable);
    enableFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netFlopEnable);
  }
  auto* dataFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_d"));
  dataFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  dataFlop->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  dataFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netFlopData);

  auto* g = latchModel->getScalarTerm(NLName("G"));
  auto* d = latchModel->getScalarTerm(NLName("D"));
  auto* q = latchModel->getScalarTerm(NLName("Q"));
  auto* qn = latchModel->getScalarTerm(NLName("QN"));
  auto* r = latchModel->getScalarTerm(NLName("R"));
  // A live clear comes from a top input; otherwise the pin is tied inactive.
  SNLScalarNet* netClear = nullptr;
  if (r != nullptr) {
    netClear = SNLScalarNet::create(top, NLName("net_rst"));
    if (clearFromInput) {
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"))
          ->setNet(netClear);
    } else {
      netClear->setType(SNLNet::Type::Assign0);
    }
  }
  // Every latch exposes its complement output, when it has one, at the top.
  const auto connectExtraPins = [&](SNLInstance* latch,
                                    const std::string& suffix) {
    if (qn != nullptr) {
      auto* netN = SNLScalarNet::create(top, NLName("net_qn" + suffix));
      SNLScalarTerm::create(top, SNLTerm::Direction::Output,
                            NLName("qn" + suffix))
          ->setNet(netN);
      latch->getInstTerm(qn)->setNet(netN);
    }
    if (r != nullptr) {
      latch->getInstTerm(r)->setNet(netClear);
    }
  };
  auto* first = SNLInstance::create(top, latchModel, NLName("data_latch"));
  first->getInstTerm(g)->setNet(netFlopEnable);
  first->getInstTerm(d)->setNet(
      shape == DataLatchShape::Loop ? netLoop : netFlopData);
  first->getInstTerm(q)->setNet(netFirst);
  connectExtraPins(first, "");
  if (shape != DataLatchShape::Single) {
    auto* second = SNLInstance::create(top, latchModel, NLName("data_latch1"));
    second->getInstTerm(g)->setNet(netFlopEnable);
    second->getInstTerm(d)->setNet(netFirst);
    second->getInstTerm(q)->setNet(netSecond);
    connectExtraPins(second, "1");
  }
  if (shape == DataLatchShape::Loop) {
    auto* gate = SNLInstance::create(top, and2Model, NLName("loop_and"));
    gate->getInstTerm(and2Model->getScalarTerm(NLName("A")))->setNet(netSecond);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("B")))->setNet(netFlopData);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("Y")))->setNet(netLoop);
  }
  if (negedgeReader) {
    // A flop on the falling edge reads the first latch directly.
    auto* netClockLow = SNLScalarNet::create(top, NLName("net_nclk"));
    auto* netNegQ = SNLScalarNet::create(top, NLName("net_qneg"));
    auto* inv = SNLInstance::create(top, invModel, NLName("clk_inv"));
    inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netClock);
    inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netClockLow);
    auto* negFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_neg"));
    negFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClockLow);
    negFlop->getInstTerm(NLDB0::getDFFData())->setNet(netFirst);
    negFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netNegQ);
    SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("qneg"))
        ->setNet(netNegQ);
  }
  return top;
}

// A latch whose output drives the clock of a flop. The latch enable is a
// registered data signal, or with `lowPhaseGated` the gate `!clk & en` of a
// latch-based memory. Either way the latch cannot become state: clock events
// must resolve to a top clock.
SNLDesign* createLatchClockDriverTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel,
    SNLDesign* invModel,
    SNLDesign* and2Model,
    bool lowPhaseGated) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netFlopEnable = SNLScalarNet::create(top, NLName("net_fen"));
  auto* netLatch = SNLScalarNet::create(top, NLName("net_lq"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  topClock->setNet(netClock);
  topEnable->setNet(netEnable);
  topData->setNet(netData);
  topOut->setNet(netQ);

  auto* enableFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_en"));
  enableFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  enableFlop->getInstTerm(NLDB0::getDFFData())->setNet(netEnable);
  enableFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netFlopEnable);

  SNLScalarNet* netGate = netFlopEnable;
  if (lowPhaseGated) {
    auto* netClockLow = SNLScalarNet::create(top, NLName("net_nclk"));
    netGate = SNLScalarNet::create(top, NLName("net_g"));
    auto* inv = SNLInstance::create(top, invModel, NLName("clk_inv"));
    inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netClock);
    inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netClockLow);
    auto* gate = SNLInstance::create(top, and2Model, NLName("gate_and"));
    gate->getInstTerm(and2Model->getScalarTerm(NLName("A")))->setNet(netClockLow);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("B")))->setNet(netFlopEnable);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("Y")))->setNet(netGate);
  }
  // The instance name marks the latch output as clock tree, as a routed
  // clock net is named, so the output is a clock carrier.
  auto* latch = SNLInstance::create(top, latchModel, NLName("clknet_latch"));
  latch->getInstTerm(latchModel->getScalarTerm(NLName("G")))->setNet(netGate);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))->setNet(netData);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netLatch);
  // The latch output is the clock of the output flop.
  auto* readFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_q"));
  readFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netLatch);
  readFlop->getInstTerm(NLDB0::getDFFData())->setNet(netEnable);
  readFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  return top;
}

// True when some connectivity skip of `model` is an opaque internal state
// whose detail mentions `text`.
bool hasOpaqueSkipWithDetail(const SequentialDesignModel& model,
                             const std::string& text) {
  return std::any_of(
      model.connectivitySkipInfoByKey.begin(),
      model.connectivitySkipInfoByKey.end(), [&](const auto& entry) {
        return entry.second.origin == ConnectivitySkipOrigin::OpaqueInternal &&
               entry.second.detail.find(text) != std::string::npos;
      });
}

// A latch open only while the clock is low and a registered write enable is
// one, `!clk & en`, as in a latch-based memory: a transparent-high latch whose
// gate is the inverted clock AND the enable, its data a flop output, and a flop
// on the rising edge reads it. With `flopReference` the storage is a flop
// updated under `en` and the reader sees the mux `en ? data : q` directly, the
// synchronous form of the latch.
SNLDesign* createLowPhaseGatedLatchTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel,
    SNLDesign* invModel,
    SNLDesign* and2Model,
    bool flopReference) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netFlopEnable = SNLScalarNet::create(top, NLName("net_fen"));
  auto* netFlopData = SNLScalarNet::create(top, NLName("net_fd"));
  auto* netRead = SNLScalarNet::create(top, NLName("net_read"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  topClock->setNet(netClock);
  topEnable->setNet(netEnable);
  topData->setNet(netData);
  topOut->setNet(netQ);

  auto* enableFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_en"));
  enableFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  enableFlop->getInstTerm(NLDB0::getDFFData())->setNet(netEnable);
  enableFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netFlopEnable);
  auto* dataFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_d"));
  dataFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  dataFlop->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  dataFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netFlopData);

  auto* invA = invModel->getScalarTerm(NLName("A"));
  auto* invY = invModel->getScalarTerm(NLName("Y"));
  auto* andA = and2Model->getScalarTerm(NLName("A"));
  auto* andB = and2Model->getScalarTerm(NLName("B"));
  auto* andY = and2Model->getScalarTerm(NLName("Y"));
  const auto addInv = [&](const std::string& instName, SNLScalarNet* in,
                          SNLScalarNet* out) {
    auto* inv = SNLInstance::create(top, invModel, NLName(instName));
    inv->getInstTerm(invA)->setNet(in);
    inv->getInstTerm(invY)->setNet(out);
  };
  const auto addAnd = [&](const std::string& instName, SNLScalarNet* a,
                          SNLScalarNet* b, SNLScalarNet* out) {
    auto* gate = SNLInstance::create(top, and2Model, NLName(instName));
    gate->getInstTerm(andA)->setNet(a);
    gate->getInstTerm(andB)->setNet(b);
    gate->getInstTerm(andY)->setNet(out);
  };
  if (flopReference) {
    // `en ? d : stored` from AND and INV gates, kept by a flop.
    auto* netEnableLow = SNLScalarNet::create(top, NLName("net_nen"));
    auto* netStored = SNLScalarNet::create(top, NLName("net_stored"));
    auto* netWrite = SNLScalarNet::create(top, NLName("net_write"));
    auto* netHold = SNLScalarNet::create(top, NLName("net_hold"));
    auto* netNoWrite = SNLScalarNet::create(top, NLName("net_nwrite"));
    auto* netNoHold = SNLScalarNet::create(top, NLName("net_nhold"));
    auto* netNeither = SNLScalarNet::create(top, NLName("net_neither"));
    addInv("en_inv", netFlopEnable, netEnableLow);
    addAnd("write_and", netFlopEnable, netFlopData, netWrite);
    addAnd("hold_and", netEnableLow, netStored, netHold);
    addInv("write_inv", netWrite, netNoWrite);
    addInv("hold_inv", netHold, netNoHold);
    addAnd("neither_and", netNoWrite, netNoHold, netNeither);
    addInv("mux_inv", netNeither, netRead);
    auto* store = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_store"));
    store->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    store->getInstTerm(NLDB0::getDFFData())->setNet(netRead);
    store->getInstTerm(NLDB0::getDFFOutput())->setNet(netStored);
  } else {
    auto* netClockLow = SNLScalarNet::create(top, NLName("net_nclk"));
    auto* netGate = SNLScalarNet::create(top, NLName("net_g"));
    addInv("clk_inv", netClock, netClockLow);
    addAnd("gate_and", netClockLow, netFlopEnable, netGate);
    auto* latch = SNLInstance::create(top, latchModel, NLName("mem_latch"));
    latch->getInstTerm(latchModel->getScalarTerm(NLName("G")))->setNet(netGate);
    latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))
        ->setNet(netFlopData);
    latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netRead);
  }
  auto* readFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_q"));
  readFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  readFlop->getInstTerm(NLDB0::getDFFData())->setNet(netRead);
  readFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  return top;
}

class ScopedDataLatchModel {
 public:
  explicit ScopedDataLatchModel(bool enabled)
      : previous_(KEPLER_FORMAL::Config::getSecDataLatchModel()) {
    KEPLER_FORMAL::Config::setSecDataLatchModel(enabled);
  }
  ~ScopedDataLatchModel() {
    KEPLER_FORMAL::Config::setSecDataLatchModel(previous_);
  }

 private:
  bool previous_;
};

class ScopedLatchAbstraction {
 public:
  explicit ScopedLatchAbstraction(bool enabled)
      : previous_(KEPLER_FORMAL::Config::getSecLatchAbstraction()) {
    KEPLER_FORMAL::Config::setSecLatchAbstraction(enabled);
  }
  ~ScopedLatchAbstraction() {
    KEPLER_FORMAL::Config::setSecLatchAbstraction(previous_);
  }

 private:
  bool previous_;
};

SNLDesign* createNamedComplementSequentialModel(
    NLLibrary* library,
    const std::string& name,
    const std::string& primaryPinName,
    const std::string& complementPinName) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* primary = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName(primaryPinName));
  auto* complement = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName(complementPinName));
  SNLDesignModeling::addInputsToClockArcs({data}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {primary, complement});
  const bool isComplement = complementPinName == primaryPinName + "N";
  if (isComplement) {
    setSingleStateSequentialModel(
        model, clock, data, {{primary, false}, {complement, true}});
  } else {
    SNLDesignModeling::SequentialModel sequentialModel;
    sequentialModel.clockedOn = makeSequentialTermExpression(clock);
    for (size_t stateIndex = 0; stateIndex < 2; ++stateIndex) {
      SNLDesignModeling::SequentialState state;
      state.nextState = makeSequentialTermExpression(data);
      sequentialModel.states.push_back(std::move(state));
    }
    sequentialModel.outputs.push_back(
        {primary, makeSequentialStateExpression(0)});
    sequentialModel.outputs.push_back(
        {complement, makeSequentialStateExpression(1)});
    SNLDesignModeling::setSequentialModel(model, sequentialModel);
  }
  return model;
}

SNLDesign* createIndependentSequentialOutputModel(
    NLLibrary* library,
    const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* goodData = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("D_GOOD"));
  auto* badData = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("D_BAD"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* latchGate = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("LATCH_GATE"));
  auto* good = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName("GOOD"));
  auto* bad = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName("BAD"));
  SNLDesignModeling::addInputsToClockArcs({goodData}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {good});
  SNLDesignModeling::addInputsToClockArcs({badData}, latchGate);
  SNLDesignModeling::addClockToOutputsArcs(latchGate, {bad});

  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  for (auto* data : {goodData, badData}) {
    SNLDesignModeling::SequentialState state;
    state.nextState = makeSequentialTermExpression(data);
    sequentialModel.states.push_back(std::move(state));
  }
  sequentialModel.outputs.push_back(
      {good, makeSequentialStateExpression(0)});
  sequentialModel.outputs.push_back(
      {bad, makeSequentialStateExpression(1)});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

SNLDesign* createComplementFirstSequentialModel(
    NLLibrary* library,
    const std::string& name,
    const std::string& primaryPinName,
    const std::string& complementPinName) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* complement = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName(complementPinName));
  auto* primary = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName(primaryPinName));
  SNLDesignModeling::addInputsToClockArcs({data}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {primary, complement});
  setSingleStateSequentialModel(
      model, clock, data, {{primary, false}, {complement, true}});
  return model;
}

SNLDesign* createSetOnlySequentialModel(NLLibrary* library,
                                        const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* set =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("S"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  SNLDesignModeling::addInputsToClockArcs({data, set}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  setSingleStateSequentialModel(model, clock, data, {{output, false}}, nullptr, set);
  return model;
}

SNLDesign* createBusSequentialModel(NLLibrary* library,
                                    const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data = SNLBusTerm::create(
      model, SNLTerm::Direction::Input, 1, 0, NLName("D"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output = SNLBusTerm::create(
      model, SNLTerm::Direction::Output, 1, 0, NLName("Q"));
  SNLDesignModeling::addInputsToClockArcs(collectBitTerms(data), clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, collectBitTerms(output));
  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  const auto dataBits = collectBitTerms(data);
  const auto outputBits = collectBitTerms(output);
  auto dataIt = dataBits.begin();
  auto outputIt = outputBits.begin();
  size_t stateIndex = 0;
  for (; dataIt != dataBits.end(); ++dataIt, ++outputIt, ++stateIndex) {
    SNLDesignModeling::SequentialState state;
    state.nextState = makeSequentialTermExpression(*dataIt);
    sequentialModel.states.push_back(std::move(state));
    sequentialModel.outputs.push_back(
        {*outputIt, makeSequentialStateExpression(stateIndex)});
  }
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

SNLDesign* createNoDataSequentialModel(NLLibrary* library,
                                       const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  return model;
}

SNLDesign* createExtraUpdatePinSequentialModel(NLLibrary* library,
                                               const std::string& name) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* address =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("A"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  SNLDesignModeling::addInputsToClockArcs({data, address}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  setSingleStateSequentialModel(model, clock, data, {{output, false}});
  return model;
}

SNLDesign* createResetSetSequentialModel(
    NLLibrary* library,
    const std::string& name,
    SNLDesignModeling::SequentialState::ClearPresetValue clearPresetValue =
        SNLDesignModeling::SequentialState::ClearPresetValue::One) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* reset =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("R"));
  auto* set =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("S"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  SNLDesignModeling::addInputsToClockArcs({data, reset, set}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  setSingleStateSequentialModel(
      model, clock, data, {{output, false}}, reset, set, clearPresetValue);
  return model;
}

SNLDesign* createScanMuxSequentialModel(NLLibrary* library,
                                        const std::string& name) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* data = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("DATA_INPUT"));
  auto* scanEnable = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("SCAN_MODE"));
  auto* scanInput = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("SERIAL_INPUT"));
  auto* clock = SNLScalarTerm::create(
      model, SNLTerm::Direction::Input, NLName("CLOCK_PIN"));
  auto* output = SNLScalarTerm::create(
      model, SNLTerm::Direction::Output, NLName("RESULT_N"));
  SNLDesignModeling::addInputsToClockArcs(
      {data, scanEnable, scanInput}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});

  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  SNLDesignModeling::SequentialState state;
  auto dataNode = state.nextState.addTerm(data);
  auto scanEnableNode = state.nextState.addTerm(scanEnable);
  auto scanInputNode = state.nextState.addTerm(scanInput);
  auto notScanEnable = state.nextState.addOperation(
      Operator::Not, {scanEnableNode});
  auto functionalData = state.nextState.addOperation(
      Operator::And, {notScanEnable, dataNode});
  auto scanData = state.nextState.addOperation(
      Operator::And, {scanEnableNode, scanInputNode});
  state.nextState.root = state.nextState.addOperation(
      Operator::Or, {functionalData, scanData});
  sequentialModel.states.push_back(std::move(state));
  sequentialModel.outputs.push_back(
      {output, makeSequentialStateExpression(0, true)});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

SNLDesign* createScanMuxSequentialTop(NLLibrary* library,
                                      const std::string& name,
                                      SNLDesign* model) {
  auto* top = SNLDesign::create(
      library, SNLDesign::Type::Standard, NLName(name));
  auto* data = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("data"));
  auto* scanEnable = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("scan_enable"));
  auto* scanInput = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("scan_input"));
  auto* clock = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("clk"));
  auto* output = SNLScalarTerm::create(
      top, SNLTerm::Direction::Output, NLName("out"));
  auto* instance = SNLInstance::create(top, model, NLName("ff0"));

  for (const auto& [topTerm, modelTermName] :
       std::vector<std::pair<SNLScalarTerm*, const char*>>{
           {data, "DATA_INPUT"},
           {scanEnable, "SCAN_MODE"},
           {scanInput, "SERIAL_INPUT"},
           {clock, "CLOCK_PIN"},
           {output, "RESULT_N"}}) {
    auto* net = SNLScalarNet::create(
        top, NLName(std::string("net_") + modelTermName));
    topTerm->setNet(net);
    instance->getInstTerm(model->getScalarTerm(NLName(modelTermName)))->setNet(net);
  }
  return top;
}


SNLDesign* createSequentialOutputPairTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel,
    const std::string& primaryPinName,
    const std::string& secondaryPinName) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topPrimary =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_primary"));
  auto* topSecondary = SNLScalarTerm::create(
      top, SNLTerm::Direction::Output, NLName("out_secondary"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netPrimary = SNLScalarNet::create(top, NLName("net_primary"));
  auto* netSecondary = SNLScalarNet::create(top, NLName("net_secondary"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topPrimary->setNet(netPrimary);
  topSecondary->setNet(netSecondary);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("D")))->setNet(netIn);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName(primaryPinName)))->setNet(
      netPrimary);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName(secondaryPinName)))->setNet(
      netSecondary);

  return top;
}

SNLDesign* createIndependentSequentialOutputTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* goodData = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("good_data"));
  auto* badData = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("bad_data"));
  auto* clock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* latchGate = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("latch_gate"));
  auto* good =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* bad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));
  auto* instance = SNLInstance::create(top, sequentialModel, NLName("ff0"));

  for (const auto& [topTerm, modelTermName] :
       std::vector<std::pair<SNLScalarTerm*, const char*>>{
           {goodData, "D_GOOD"},
           {badData, "D_BAD"},
           {clock, "CK"},
           {latchGate, "LATCH_GATE"},
           {good, "GOOD"},
           {bad, "BAD"}}) {
    auto* net = SNLScalarNet::create(
        top, NLName(std::string("net_") + modelTermName));
    topTerm->setNet(net);
    instance->getInstTerm(
        sequentialModel->getScalarTerm(NLName(modelTermName)))->setNet(net);
  }
  return top;
}

SNLDesign* createSetOnlySequentialTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topSet =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("set"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netSet = SNLScalarNet::create(top, NLName("net_set"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topSet->setNet(netSet);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("D")))->setNet(netIn);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("S")))->setNet(netSet);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("Q")))->setNet(netOut);

  return top;
}

SNLDesign* createBusSequentialTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn = SNLBusTerm::create(
      top, SNLTerm::Direction::Input, 1, 0, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut = SNLBusTerm::create(
      top, SNLTerm::Direction::Output, 1, 0, NLName("out"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLBusNet::create(top, 1, 0, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLBusNet::create(top, 1, 0, NLName("net_out"));

  topClock->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);

  auto* modelData = sequentialModel->getBusTerm(NLName("D"));
  auto* modelOutput = sequentialModel->getBusTerm(NLName("Q"));
  for (int bit = 0; bit <= 1; ++bit) {
    topIn->getBit(bit)->setNet(netIn->getBit(bit));
    topOut->getBit(bit)->setNet(netOut->getBit(bit));
    seq->getInstTerm(modelData->getBit(bit))->setNet(netIn->getBit(bit));
    seq->getInstTerm(modelOutput->getBit(bit))->setNet(netOut->getBit(bit));
  }

  return top;
}


SNLDesign* createNoDataSequentialTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topClock->setNet(netClock);
  topOut->setNet(netOut);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("Q")))->setNet(netOut);

  return top;
}

SNLDesign* createExtraUpdatePinSequentialTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topAddr =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("addr"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netAddr = SNLScalarNet::create(top, NLName("net_addr"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topAddr->setNet(netAddr);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("D")))->setNet(netIn);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("A")))->setNet(netAddr);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("Q")))->setNet(netOut);

  return top;
}

SNLDesign* createPartialCoverageNoDriverTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netData = SNLScalarNet::create(top, NLName("net_data"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad->setNet(netQ);

  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createPartialCoverageNoDriverDataConeTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* andModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* andGate = SNLInstance::create(top, andModel, NLName("data_gate"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netFloating = SNLScalarNet::create(top, NLName("net_floating"));
  auto* netData = SNLScalarNet::create(top, NLName("net_data"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad->setNet(netQ);

  andGate->getInstTerm(andModel->getScalarTerm(NLName("A")))->setNet(netIn);
  andGate->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(netFloating);
  andGate->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createPartialCoverageDrivenTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad->setNet(netQ);

  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createPartialCoverageMultiDriverTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topInA =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in_a"));
  auto* topInB =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in_b"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* inv0 = SNLInstance::create(top, invModel, NLName("inv0"));
  auto* inv1 = SNLInstance::create(top, invModel, NLName("inv1"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* netInA = SNLScalarNet::create(top, NLName("net_in_a"));
  auto* netInB = SNLScalarNet::create(top, NLName("net_in_b"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netMulti = SNLScalarNet::create(top, NLName("net_multi"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topInA->setNet(netInA);
  topInB->setNet(netInB);
  topClock->setNet(netClock);
  topGood->setNet(netInA);
  topBad->setNet(netQ);

  inv0->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netInA);
  inv0->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netMulti);
  inv1->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netInB);
  inv1->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netMulti);

  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netMulti);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createPartialCoverageLogicalLoopTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topSel =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("sel"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* assign = SNLInstance::create(top, NLDB0::getAssign(), NLName("assign0"));
  auto* mux = SNLInstance::create(top, NLDB0::getMux2(), NLName("mux0"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netSel = SNLScalarNet::create(top, NLName("net_sel"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netLoopSeed = SNLScalarNet::create(top, NLName("net_loop_seed"));
  auto* netLoopIn = SNLScalarNet::create(top, NLName("net_loop_in"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topSel->setNet(netSel);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad->setNet(netQ);

  assign->getInstTerm(NLDB0::getAssignInput())->setNet(netLoopIn);
  assign->getInstTerm(NLDB0::getAssignOutput())->setNet(netLoopSeed);

  mux->getInstTerm(NLDB0::getMux2InputA()->getBit(0))->setNet(netLoopSeed);
  mux->getInstTerm(NLDB0::getMux2InputB()->getBit(0))->setNet(netIn);
  mux->getInstTerm(NLDB0::getMux2Select())->setNet(netSel);
  mux->getInstTerm(NLDB0::getMux2Output()->getBit(0))->setNet(netLoopIn);

  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netLoopSeed);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createUnsupportedPrimitiveCoverageTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topGood =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("good"));
  auto* topBad =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("bad"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topGood->setNet(netIn);
  topBad->setNet(netOut);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("Q")))->setNet(netOut);

  return top;
}

SNLDesign* createCombinationalInvTop(NLLibrary* library,
                                     const std::string& name,
                                     SNLDesign* invModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* inv = SNLInstance::create(top, invModel, NLName("inv0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topOut->setNet(netOut);
  inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netIn);
  inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netOut);

  return top;
}

SNLDesign* createResetSetSequentialTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* sequentialModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topReset =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"));
  auto* topSet =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("set"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* seq = SNLInstance::create(top, sequentialModel, NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netReset = SNLScalarNet::create(top, NLName("net_rst"));
  auto* netSet = SNLScalarNet::create(top, NLName("net_set"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topReset->setNet(netReset);
  topSet->setNet(netSet);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("D")))->setNet(netIn);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("R")))->setNet(netReset);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("S")))->setNet(netSet);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  seq->getInstTerm(sequentialModel->getScalarTerm(NLName("Q")))->setNet(netOut);

  return top;
}

void SequentialEquivalenceStrategyTests::
    expectMalformedSequentialExpressionUnsupported(
        MalformedSequentialExpression fault,
        const char* expectedReason) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);

  using Expression = SNLDesignModeling::BooleanExpression;
  using Operator = Expression::Operator;
  Expression expression;
  const auto dataNode =
      expression.addTerm(model->getScalarTerm(NLName("D")));
  switch (fault) {
    case MalformedSequentialExpression::InvalidRoot:
      break;
    case MalformedSequentialExpression::UnmappedTerminal: {
      auto* foreignModel = SNLDesign::create(
          primitives, SNLDesign::Type::Primitive, NLName("FOREIGN"));
      auto* foreignTerm = SNLScalarTerm::create(
          foreignModel, SNLTerm::Direction::Input, NLName("A"));
      const auto foreignNode = expression.addTerm(foreignTerm);
      expression.root =
          expression.addOperation(Operator::And, {dataNode, foreignNode});
      break;
    }
    case MalformedSequentialExpression::UnmappedState: {
      const auto stateNode = expression.addState(1);
      expression.root =
          expression.addOperation(Operator::And, {dataNode, stateNode});
      break;
    }
    case MalformedSequentialExpression::StateWithoutOutput: {
      SNLDesignModeling::SequentialState hiddenState;
      hiddenState.nextState.root = hiddenState.nextState.addTerm(
          model->getScalarTerm(NLName("D")));
      sequentialModel.states.push_back(std::move(hiddenState));
      const auto stateNode = expression.addState(1);
      expression.root =
          expression.addOperation(Operator::And, {dataNode, stateNode});
      break;
    }
    case MalformedSequentialExpression::OutOfRangeOperand:
      expression.root =
          expression.addOperation(Operator::And, {dataNode, 1000});
      break;
  }
  sequentialModel.states.front().nextState = std::move(expression);
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_FALSE(extracted.skippedObservedOutputs.empty());
  EXPECT_TRUE(std::any_of(
      extracted.skippedObservedOutputs.begin(),
      extracted.skippedObservedOutputs.end(),
      [&](const SignalKey& key) {
        const auto skip = extracted.connectivitySkipInfoByKey.find(key);
        return skip != extracted.connectivitySkipInfoByKey.end() &&
               skip->second.origin == ConnectivitySkipOrigin::OpaqueInternal &&
               skip->second.detail.find(expectedReason) != std::string::npos;
      }));
}

void SequentialEquivalenceStrategyTests::
    expectUnreferencedSequentialStateWithoutOutputIgnored() {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  SNLDesignModeling::SequentialState hiddenState;
  const auto dataNode =
      hiddenState.nextState.addTerm(model->getScalarTerm(NLName("D")));
  hiddenState.nextState.root = hiddenState.nextState.addOperation(
      SNLDesignModeling::BooleanExpression::Operator::Not, {dataNode});
  sequentialModel.states.push_back(std::move(hiddenState));
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs.size(), 2u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
}

SNLDesign* createDffreTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topReset =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("rst"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* ff = SNLInstance::create(top, NLDB0::getDFFRE(), NLName("ff0"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netReset = SNLScalarNet::create(top, NLName("net_rst"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topEnable->setNet(netEnable);
  topReset->setNet(netReset);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  ff->getInstTerm(NLDB0::getDFFREData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFREEnable())->setNet(netEnable);
  ff->getInstTerm(NLDB0::getDFFREReset())->setNet(netReset);
  ff->getInstTerm(NLDB0::getDFFREClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFREOutput())->setNet(netOut);

  return top;
}

SNLDesign* createOpaqueClockGateLatchModel(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("DLATCH_N"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("GATE"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  return model;
}

SNLScalarTerm* getLatchGateTerm(SNLDesign* model) {
  if (auto* gate = model->getScalarTerm(NLName("GATE"))) {
    return gate;
  }
  return model->getScalarTerm(NLName("E"));
}

SNLDesign* createDirectLatchTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* latchModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topData =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("data"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("enable"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));
  auto* latch = SNLInstance::create(top, latchModel, NLName("latch0"));

  auto* netData = SNLScalarNet::create(top, NLName("net_data"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_enable"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));
  topData->setNet(netData);
  topEnable->setNet(netEnable);
  topOut->setNet(netOut);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))->setNet(netData);
  latch->getInstTerm(getLatchGateTerm(latchModel))->setNet(netEnable);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netOut);
  return top;
}

SNLDesign* createConstantLowModel(NLLibrary* library) {
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("CONB"));
  SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("LO"));
  SNLDesignModeling::setTruthTable(
      model, SNLTruthTable(0, 0, SNLTruthTable::fullDependencies(0)));
  return model;
}

SNLDesign* createClockGateLatchDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* andModel,
    SNLDesign* latchModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* latch = SNLInstance::create(top, latchModel, NLName("clock_gate_i.en_latch"));
  auto* gateAnd = SNLInstance::create(top, andModel, NLName("clock_gate_i.and_clk"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netLatchQ = SNLScalarNet::create(top, NLName("net_latch_q"));
  auto* netGatedClock = SNLScalarNet::create(top, NLName("net_gated_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topEnable->setNet(netEnable);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  latch->getInstTerm(latchModel->getScalarTerm(NLName("D")))->setNet(netEnable);
  latch->getInstTerm(getLatchGateTerm(latchModel))->setNet(netClock);
  latch->getInstTerm(latchModel->getScalarTerm(NLName("Q")))->setNet(netLatchQ);

  gateAnd->getInstTerm(andModel->getScalarTerm(NLName("A")))->setNet(netClock);
  gateAnd->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(netLatchQ);
  gateAnd->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(netGatedClock);

  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netGatedClock);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netOut);

  return top;
}

// Integrated clock gate primitive ICG_AND, as a Liberty statetable describes
// it: a latch open while CK is low samples E, and GCK is CK AND the latched
// enable, so the output reads both the state and an input.
SNLDesign* createIntegratedClockGateModel(NLLibrary* library) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName("ICG_AND"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* enable =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("E"));
  auto* gated =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("GCK"));
  SNLDesignModeling::addInputsToClockArcs({enable}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {gated});
  SNLDesignModeling::addCombinatorialArcs({clock}, {gated});
  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.kind = SNLDesignModeling::SequentialModel::Kind::Latch;
  SNLDesignModeling::BooleanExpression open;
  open.root = open.addOperation(Operator::Not, {open.addTerm(clock)});
  sequentialModel.clockedOn = open;
  SNLDesignModeling::SequentialState state;
  state.nextState = makeSequentialTermExpression(enable);
  sequentialModel.states.push_back(std::move(state));
  SNLDesignModeling::BooleanExpression output;
  output.root = output.addOperation(
      Operator::And, {output.addTerm(clock), output.addState(0)});
  sequentialModel.outputs.push_back({gated, output});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

// A flop clocked by an integrated clock gate on `clk` with enable `en`, or by
// `clk` itself when `ungated`.
SNLDesign* createIntegratedClockGateTop(
    NLLibrary* library, const std::string& name, SNLDesign* gateModel,
    bool ungated = false) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
  auto* netData = SNLScalarNet::create(top, NLName("net_d"));
  auto* netGated = SNLScalarNet::create(top, NLName("net_gclk"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));
  SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"))
      ->setNet(netClock);
  SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"))
      ->setNet(netEnable);
  SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("d"))
      ->setNet(netData);
  SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("q"))
      ->setNet(netQ);
  auto* gate = SNLInstance::create(top, gateModel, NLName("clock_gate"));
  gate->getInstTerm(gateModel->getScalarTerm(NLName("CK")))->setNet(netClock);
  gate->getInstTerm(gateModel->getScalarTerm(NLName("E")))->setNet(netEnable);
  gate->getInstTerm(gateModel->getScalarTerm(NLName("GCK")))->setNet(netGated);
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff"));
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(ungated ? netClock : netGated);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);
  return top;
}

// Flop primitive DFF_MULTI_OUT with clear `R` and preset `S`. Its outputs read
// the state IQ through each expression operator: Q = IQ, X = IQ xor A,
// N = IQ and not (A or B), and K = IQ and 1.
SNLDesign* createMultiOutputFlopModel(NLLibrary* library) {
  using Expression = SNLDesignModeling::BooleanExpression;
  using Operator = Expression::Operator;
  auto* model = SNLDesign::create(
      library, SNLDesign::Type::Primitive, NLName("DFF_MULTI_OUT"));
  const auto addTerm = [&](SNLTerm::Direction direction, const char* name) {
    return SNLScalarTerm::create(model, direction, NLName(name));
  };
  auto* clock = addTerm(SNLTerm::Direction::Input, "CK");
  auto* data = addTerm(SNLTerm::Direction::Input, "D");
  auto* clear = addTerm(SNLTerm::Direction::Input, "R");
  auto* preset = addTerm(SNLTerm::Direction::Input, "S");
  auto* a = addTerm(SNLTerm::Direction::Input, "A");
  auto* b = addTerm(SNLTerm::Direction::Input, "B");
  auto* q = addTerm(SNLTerm::Direction::Output, "Q");
  auto* x = addTerm(SNLTerm::Direction::Output, "X");
  auto* n = addTerm(SNLTerm::Direction::Output, "N");
  auto* k = addTerm(SNLTerm::Direction::Output, "K");
  SNLDesignModeling::addInputsToClockArcs({data, clear, preset}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {q, x, n, k});
  SNLDesignModeling::addCombinatorialArcs({a}, {x});
  SNLDesignModeling::addCombinatorialArcs({a, b}, {n});

  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  SNLDesignModeling::SequentialState state;
  state.nextState = makeSequentialTermExpression(data);
  state.clear = makeSequentialTermExpression(clear);
  state.preset = makeSequentialTermExpression(preset);
  state.clearPresetValue =
      SNLDesignModeling::SequentialState::ClearPresetValue::Zero;
  sequentialModel.states.push_back(std::move(state));

  sequentialModel.outputs.push_back({q, makeSequentialStateExpression(0)});
  Expression xorFunction;
  xorFunction.root = xorFunction.addOperation(
      Operator::Xor, {xorFunction.addState(0), xorFunction.addTerm(a)});
  sequentialModel.outputs.push_back({x, xorFunction});
  Expression norFunction;
  const auto orNode = norFunction.addOperation(
      Operator::Or, {norFunction.addTerm(a), norFunction.addTerm(b)});
  const auto norNode = norFunction.addOperation(Operator::Not, {orNode});
  norFunction.root = norFunction.addOperation(
      Operator::And, {norFunction.addState(0), norNode});
  sequentialModel.outputs.push_back({n, norFunction});
  Expression constantFunction;
  constantFunction.root = constantFunction.addOperation(
      Operator::And,
      {constantFunction.addState(0), constantFunction.addConstant(true)});
  sequentialModel.outputs.push_back({k, constantFunction});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

// Flop primitive whose output Y is the state AND its inputs I0 .. I<n-1>.
SNLDesign* createWideOutputFlopModel(
    NLLibrary* library, const std::string& name, size_t inputCount) {
  using Expression = SNLDesignModeling::BooleanExpression;
  auto* model =
      SNLDesign::create(library, SNLDesign::Type::Primitive, NLName(name));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  Expression function;
  std::vector<Expression::NodeID> operands{function.addState(0)};
  SNLDesignModeling::BitTerms inputs;
  for (size_t i = 0; i < inputCount; ++i) {
    auto* input = SNLScalarTerm::create(
        model, SNLTerm::Direction::Input, NLName("I" + std::to_string(i)));
    inputs.push_back(input);
    operands.push_back(function.addTerm(input));
  }
  function.root =
      function.addOperation(Expression::Operator::And, std::move(operands));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Y"));
  SNLDesignModeling::addInputsToClockArcs({data}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  SNLDesignModeling::addCombinatorialArcs(inputs, {output});

  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  SNLDesignModeling::SequentialState state;
  state.nextState = makeSequentialTermExpression(data);
  sequentialModel.states.push_back(std::move(state));
  sequentialModel.outputs.push_back({output, function});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  return model;
}

// One instance `cell` of `model` with every pin on a top port of its name.
SNLDesign* createSingleCellTop(
    NLLibrary* library, const std::string& name, SNLDesign* model) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* cell = SNLInstance::create(top, model, NLName("cell"));
  for (auto* term : model->getScalarTerms()) {
    auto* net = SNLScalarNet::create(
        top, NLName("net_" + term->getName().getString()));
    SNLScalarTerm::create(top, term->getDirection(), term->getName())
        ->setNet(net);
    cell->getInstTerm(term)->setNet(net);
  }
  return top;
}

SNLDesign* createClockTreeBufferedDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* bufferModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* rootBuffer =
      SNLInstance::create(top, bufferModel, NLName("wire4069"));
  auto* clockBuffer =
      SNLInstance::create(top, bufferModel, NLName("clkbuf_leaf_0_clk"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netClockRoot = SNLScalarNet::create(top, NLName("net4068"));
  auto* netLeafClock = SNLScalarNet::create(top, NLName("clknet_leaf_0_clk"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  rootBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("A")))->setNet(
      netClock);
  rootBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("Y")))->setNet(
      netClockRoot);

  clockBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("A")))->setNet(
      netClockRoot);
  clockBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("Y")))->setNet(
      netLeafClock);

  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netLeafClock);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netOut);

  return top;
}

SNLDesign* createDataBufferedDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* bufferModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* dataBuffer =
      SNLInstance::create(top, bufferModel, NLName("data_buffer"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netData = SNLScalarNet::create(top, NLName("net_data"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netOut);

  dataBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("A")))->setNet(
      netIn);
  dataBuffer->getInstTerm(bufferModel->getScalarTerm(NLName("Y")))->setNet(
      netData);

  ff->getInstTerm(NLDB0::getDFFData())->setNet(netData);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netOut);

  return top;
}

SNLDesign* createInvertedClockDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* invModel,
    const std::string& invInstanceName = "inv0") {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* inv = SNLInstance::create(top, invModel, NLName(invInstanceName));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netClockN = SNLScalarNet::create(top, NLName("net_clk_n"));
  auto* netQ = SNLScalarNet::create(top, NLName("net_q"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netQ);

  inv->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netClock);
  inv->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(netClockN);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClockN);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  return top;
}

SNLDesign* createPosToNegSameDomainTop(
    NLLibrary* library,
    const std::string& name) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* posFf = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_pos"));
  auto* negFf = SNLInstance::create(top, NLDB0::getDFFN(), NLName("ff_neg"));

  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netPosQ = SNLScalarNet::create(top, NLName("net_pos_q"));
  auto* netNegQ = SNLScalarNet::create(top, NLName("net_neg_q"));

  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netNegQ);

  posFf->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  posFf->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  posFf->getInstTerm(NLDB0::getDFFOutput())->setNet(netPosQ);

  negFf->getInstTerm(NLDB0::getDFFNData())->setNet(netPosQ);
  negFf->getInstTerm(NLDB0::getDFFNClock())->setNet(netClock);
  negFf->getInstTerm(NLDB0::getDFFNOutput())->setNet(netNegQ);

  return top;
}

SNLDesign* createMultiClockDomainOutputTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* andModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topInA =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in_a"));
  auto* topInB =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in_b"));
  auto* topClockA =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("a_clk"));
  auto* topClockB =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("b_clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  auto* ffA = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_a"));
  auto* ffB = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_b"));
  auto* andInst = SNLInstance::create(top, andModel, NLName("and_domains"));

  auto* netInA = SNLScalarNet::create(top, NLName("net_in_a"));
  auto* netInB = SNLScalarNet::create(top, NLName("net_in_b"));
  auto* netClockA = SNLScalarNet::create(top, NLName("net_a_clk"));
  auto* netClockB = SNLScalarNet::create(top, NLName("net_b_clk"));
  auto* netQa = SNLScalarNet::create(top, NLName("net_qa"));
  auto* netQb = SNLScalarNet::create(top, NLName("net_qb"));
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topInA->setNet(netInA);
  topInB->setNet(netInB);
  topClockA->setNet(netClockA);
  topClockB->setNet(netClockB);
  topOut->setNet(netOut);

  ffA->getInstTerm(NLDB0::getDFFData())->setNet(netInA);
  ffA->getInstTerm(NLDB0::getDFFClock())->setNet(netClockA);
  ffA->getInstTerm(NLDB0::getDFFOutput())->setNet(netQa);
  ffB->getInstTerm(NLDB0::getDFFData())->setNet(netInB);
  ffB->getInstTerm(NLDB0::getDFFClock())->setNet(netClockB);
  ffB->getInstTerm(NLDB0::getDFFOutput())->setNet(netQb);
  andInst->getInstTerm(andModel->getScalarTerm(NLName("A")))->setNet(netQa);
  andInst->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(netQb);
  andInst->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(netOut);

  return top;
}

// Builds a top with clock inputs a_clk and b_clk for the clock-edge tests.
class ClockDomainTop {
 public:
  ClockDomainTop(NLLibrary* library, const std::string& name)
      : top_(SNLDesign::create(library, SNLDesign::Type::Standard,
                               NLName(name))) {
    clockA_ = input("a_clk");
    clockB_ = input("b_clk");
  }

  SNLDesign* top() const { return top_; }
  SNLScalarNet* clockA() const { return clockA_; }
  SNLScalarNet* clockB() const { return clockB_; }

  SNLScalarNet* input(const std::string& name) {
    auto* term = SNLScalarTerm::create(top_, SNLTerm::Direction::Input,
                                       NLName(name));
    auto* net = SNLScalarNet::create(top_, NLName("net_" + name));
    term->setNet(net);
    return net;
  }

  void output(const std::string& name, SNLScalarNet* net) {
    SNLScalarTerm::create(top_, SNLTerm::Direction::Output, NLName(name))
        ->setNet(net);
  }

  SNLScalarNet* flop(const std::string& name, SNLScalarNet* data,
                     SNLScalarNet* clock, bool falling = false) {
    auto* instance = SNLInstance::create(
        top_, falling ? NLDB0::getDFFN() : NLDB0::getDFF(), NLName(name));
    auto* q = SNLScalarNet::create(top_, NLName(name + "_q"));
    instance->getInstTerm(falling ? NLDB0::getDFFNData() : NLDB0::getDFFData())
        ->setNet(data);
    instance->getInstTerm(falling ? NLDB0::getDFFNClock()
                                  : NLDB0::getDFFClock())
        ->setNet(clock);
    instance->getInstTerm(falling ? NLDB0::getDFFNOutput()
                                  : NLDB0::getDFFOutput())
        ->setNet(q);
    return q;
  }

  SNLScalarNet* gate(SNLDesign* model, const std::string& name,
                     SNLScalarNet* input) {
    auto* instance = SNLInstance::create(top_, model, NLName(name));
    auto* output = SNLScalarNet::create(top_, NLName(name + "_y"));
    instance->getInstTerm(model->getScalarTerm(NLName("A")))->setNet(input);
    instance->getInstTerm(model->getScalarTerm(NLName("Y")))->setNet(output);
    return output;
  }

  // An instance of `model` with its input pins connected by name. Returns
  // the net on the pin `output`, `outputNet` when one is given.
  SNLScalarNet* instance(
      SNLDesign* model, const std::string& name,
      const std::vector<std::pair<std::string, SNLScalarNet*>>& inputs,
      const std::string& output, SNLScalarNet* outputNet = nullptr) {
    auto* instance = SNLInstance::create(top_, model, NLName(name));
    for (const auto& [pin, net] : inputs) {
      instance->getInstTerm(model->getScalarTerm(NLName(pin)))->setNet(net);
    }
    if (outputNet == nullptr) {
      outputNet = SNLScalarNet::create(top_, NLName(name + "_" + output));
    }
    instance->getInstTerm(model->getScalarTerm(NLName(output)))
        ->setNet(outputNet);
    return outputNet;
  }

 private:
  SNLDesign* top_ = nullptr;
  SNLScalarNet* clockA_ = nullptr;
  SNLScalarNet* clockB_ = nullptr;
};

// `out` reads a register on b_clk that samples a register on a_clk; `out2`
// is a second such crossing.
enum class CrossingVariant {
  Plain,
  // The crossing goes through two inverters.
  DoubleInverted,
  // The b_clk register samples a copy of `in` taken on b_clk: equal to Plain
  // only when the two clocks always have their edges together.
  ResampledOnB,
};

SNLDesign* createClockCrossingTop(NLLibrary* library, const std::string& name,
                                  SNLDesign* invModel,
                                  CrossingVariant variant) {
  ClockDomainTop top(library, name);
  auto* in = top.input("in");
  auto* in2 = top.input("in2");
  SNLScalarNet* crossing = nullptr;
  if (variant == CrossingVariant::ResampledOnB) {
    crossing = top.flop("ff_c", in, top.clockB());
  } else {
    crossing = top.flop("ff_a", in, top.clockA());
    if (variant == CrossingVariant::DoubleInverted) {
      crossing = top.gate(invModel, "inv1",
                          top.gate(invModel, "inv0", crossing));
    }
  }
  top.output("out", top.flop("ff_b", crossing, top.clockB()));
  top.output("out2", top.flop("ff_y", top.flop("ff_x", in2, top.clockA()),
                              top.clockB()));
  return top.top();
}

// `out` reads, through a register on b_clk, a two-word memory written on
// a_clk; `out2` is a crossing between two registers.
enum class MemoryCrossingVariant {
  Plain,
  // The read data goes through two inverters.
  DoubleInverted,
  // The memory is written on b_clk.
  WrittenOnB,
  // Plain, and `out3` shows a register on the falling edge of a_clk.
  WithFallingEdgeRegister,
};

SNLDesign* createMemoryCrossingTop(NLLibrary* library, const std::string& name,
                                   SNLDesign* invModel,
                                   MemoryCrossingVariant variant) {
  ClockDomainTop top(library, name);
  auto* memoryModel = NLDB0::getOrCreateMemory({1, 2, 1, 1, 1});
  auto* memory = SNLInstance::create(top.top(), memoryModel, NLName("mem0"));
  const auto connect = [&](SNLBusTerm* term, SNLScalarNet* net) {
    for (int bit = std::min(term->getLSB(), term->getMSB());
         bit <= std::max(term->getLSB(), term->getMSB()); ++bit) {
      memory->getInstTerm(term->getBit(bit))->setNet(net);
    }
  };
  connect(NLDB0::getMemoryWriteAddress(memoryModel), top.input("wa"));
  connect(NLDB0::getMemoryWriteData(memoryModel), top.input("wd"));
  connect(NLDB0::getMemoryWriteEnable(memoryModel), top.input("we"));
  connect(NLDB0::getMemoryReadAddress(memoryModel), top.input("ra"));
  auto* data = SNLScalarNet::create(top.top(), NLName("net_rd"));
  connect(NLDB0::getMemoryReadData(memoryModel), data);
  memory->getInstTerm(NLDB0::getMemoryClock(memoryModel))
      ->setNet(variant == MemoryCrossingVariant::WrittenOnB ? top.clockB()
                                                            : top.clockA());
  if (variant == MemoryCrossingVariant::DoubleInverted) {
    data = top.gate(invModel, "inv1", top.gate(invModel, "inv0", data));
  }
  top.output("out", top.flop("ff_b", data, top.clockB()));
  top.output("out2", top.flop("ff_y", top.flop("ff_x", top.input("in2"),
                                               top.clockA()),
                              top.clockB()));
  if (variant == MemoryCrossingVariant::WithFallingEdgeRegister) {
    top.output("out3", top.flop("ff_n", top.input("in3"), top.clockA(), true));
  }
  return top.top();
}

SNLDesign* createConstantDrivenDffTop(
    NLLibrary* library,
    const std::string& name,
    SNLDesign* anchorModel) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out"));

  // Keep a second harmless child so DNL materializes the driverless net below.
  SNLInstance::create(top, anchorModel, NLName("dnl_anchor"));
  auto* ff = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff0"));

  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netConstant = SNLScalarNet::create(top, NLName("net_const"));
  netConstant->setType(SNLNet::Type::Assign0);
  auto* netOut = SNLScalarNet::create(top, NLName("net_out"));

  topClock->setNet(netClock);
  topOut->setNet(netOut);

  ff->getInstTerm(NLDB0::getDFFData())->setNet(netConstant);
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netOut);

  return top;
}

SignalKey findKeyByDisplayName(const SequentialDesignModel& model,
                               const std::string& displayName) {
  for (const auto& [key, currentName] : model.displayNameByKey) {
    if (currentName == displayName) {
      return key;
    }
  }
  throw std::runtime_error("Missing display name in extracted model: " + displayName);
}

void expectOpaqueOutputSkipWithReason(
    const SequentialDesignModel& model,
    const std::string& reason) {
  EXPECT_FALSE(model.hasUnsupportedFeatures());
  ASSERT_FALSE(model.skippedObservedOutputs.empty());
  EXPECT_TRUE(std::any_of(
      model.skippedObservedOutputs.begin(),
      model.skippedObservedOutputs.end(),
      [&](const SignalKey& key) {
        const auto skip = model.connectivitySkipInfoByKey.find(key);
        return skip != model.connectivitySkipInfoByKey.end() &&
               skip->second.origin == ConnectivitySkipOrigin::OpaqueInternal &&
               skip->second.detail.find(reason) != std::string::npos;
      }));
}

std::vector<std::string> findOpaqueReachedOutputNamesForTest(
    SNLDesign* top,
    const std::string& opaqueOutputName) {
  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  const auto opaqueTerm =
      detail::findTermByDisplayNameForTest(dnl, opaqueOutputName);
  if (!opaqueTerm.has_value()) {
    throw std::runtime_error(
        "Missing opaque output terminal: " + opaqueOutputName);
  }

  const SecNetlistChecks checks(dnl);
  const auto reached = checks.findTopOutputsReachedByOpaqueTerminals(
      {{*opaqueTerm, "test opaque terminal"}});
  std::vector<std::string> names;
  names.reserve(reached.size());
  for (const auto& output : reached) {
    names.push_back(detail::getTerminalDisplayNameForTest(
        dnl->getDNLTerminalFromID(output.topOutputTermID)));
  }
  std::sort(names.begin(), names.end());
  return names;
}

std::optional<KEPLER_FORMAL::BuildPrimaryOutputClauses::SkippedOutputInfo>
buildStrictOpaqueOutputForTest(
    SNLDesign* top,
    const std::string& opaqueOutputName,
    const std::string& topOutputName) {
  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  const auto opaqueTerm =
      detail::findTermByDisplayNameForTest(dnl, opaqueOutputName);
  const auto topOutput =
      detail::findTermByDisplayNameForTest(dnl, topOutputName);
  if (!opaqueTerm.has_value() || !topOutput.has_value()) {
    throw std::runtime_error("Missing strict opaque-builder test terminal");
  }

  KEPLER_FORMAL::BuildPrimaryOutputClauses builder;
  builder.setRetainDnl(true);
  builder.collect();
  auto inputs = builder.getInputs();
  inputs.erase(std::remove(inputs.begin(), inputs.end(), *opaqueTerm),
               inputs.end());
  builder.setInputs(inputs);
  builder.setOutputs({*topOutput});
  builder.setStopAtOpaqueInternalOutputs(true);
  builder.build();

  const auto skipped = builder.getSkippedOutputs().find(*topOutput);
  if (skipped == builder.getSkippedOutputs().end()) {
    return std::nullopt;
  }
  return skipped->second;
}

void expectAllExpressionSupportIsPublished(const SequentialDesignModel& model) {
  std::unordered_set<size_t> publishedVars;
  for (const auto& key : model.environmentInputs) {
    const auto varIt = model.inputVarByKey.find(key);
    if (varIt != model.inputVarByKey.end()) {
      publishedVars.insert(varIt->second);
    }
  }
  for (const auto& key : model.stateBits) {
    const auto varIt = model.inputVarByKey.find(key);
    if (varIt != model.inputVarByKey.end()) {
      publishedVars.insert(varIt->second);
    }
  }

  auto checkExpr = [&](const char* expressionKind,
                       const SignalKey& key,
                       BoolExpr* expr) {
    ASSERT_NE(expr, nullptr);
    const auto nameIt = model.displayNameByKey.find(key);
    const std::string displayName =
        nameIt == model.displayNameByKey.end() ? signalKeyToString(key)
                                               : nameIt->second;
    for (const auto varID : expr->getSupportVars()) {
      if (varID < 2) {
        continue;
      }
      EXPECT_NE(publishedVars.find(varID), publishedVars.end())
          << expressionKind << " `" << displayName
          << "` references unpublished variable " << varID;
    }
  };

  for (const auto& [key, expr] : model.observedOutputExprByKey) {
    checkExpr("observed output", key, expr);
  }
  for (const auto& [key, expr] : model.nextStateExprByStateKey) {
    checkExpr("next-state expression", key, expr);
  }
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       EmitSecDiagIsQuietWithoutDiagnosticEnvironment) {
  const ScopedUnsetEnvVar secDiag("KEPLER_SEC_DIAG");
  const ScopedUnsetEnvVar kiDiag("KEPLER_SEC_KI_DIAG");
  const ScopedUnsetEnvVar pdrStats("KEPLER_SEC_PDR_STATS");
  const ScopedUnsetEnvVar pdrTrace("KEPLER_SEC_PDR_TRACE");
  const ScopedUnsetEnvVar summaryStats("KEPLER_SEC_SUMMARY_STATS");

  testing::internal::CaptureStderr();
  emitSecDiag("SEC diag: should stay quiet");
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_TRUE(stderrOutput.empty()) << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       EmitSecDiagWritesWithDiagnosticEnvironment) {
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  emitSecDiag("SEC diag: visible ", 42);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_NE(stderrOutput.find("SEC diag: visible 42"), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecEngineProofProgressListsUnprovenOutputs) {
  const SequentialEquivalenceProofProgress progress =
      detail::buildSecEngineProofProgress(
          "IMC",
          {"wide_out0", "wide_out1", "wide_out2"},
          /*totalOutputCount=*/3,
          /*provenOutputCount=*/1);
  const std::vector<std::string> lines =
      detail::buildSecEngineProofProgressDiagLines(
          "IMC",
          {"wide_out0", "wide_out1", "wide_out2"},
          /*totalOutputCount=*/3,
          /*provenOutputCount=*/1);

  EXPECT_EQ(progress.engineLabel, "IMC");
  EXPECT_EQ(progress.provenOutputs, 1u);
  EXPECT_EQ(progress.totalOutputs, 3u);
  ASSERT_EQ(progress.unprovenOutputs.size(), 2u);
  EXPECT_EQ(progress.unprovenOutputs[0].index, 1u);
  EXPECT_EQ(progress.unprovenOutputs[0].name, "wide_out1");
  EXPECT_EQ(progress.unprovenOutputs[1].index, 2u);
  EXPECT_EQ(progress.unprovenOutputs[1].name, "wide_out2");
  ASSERT_EQ(lines.size(), 3u);
  EXPECT_EQ(lines[0], "SEC diag: SEC IMC proven outputs: 1/3");
  EXPECT_EQ(
      lines[1], "SEC diag: SEC IMC not proven output[1]=wide_out1");
  EXPECT_EQ(
      lines[2], "SEC diag: SEC IMC not proven output[2]=wide_out2");
}

TEST_F(SequentialEquivalenceStrategyTests,
       BinarySecProvesUninitializedDffOutputOnThreeValuedValues) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives = NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* invModel = createInvModel(primitives);

  auto* top0 =
      createDffTop(library, "top0", invModel, false, false, "in", "out", "ff0");
  auto* top1 =
      createDffTop(library, "top1", invModel, false, false, "in", "out", "ff1");

  auto strategy = makeBinarySecStrategy(top0, top1, SecEngine::Pdr);
  const auto result = strategy.run(2);

  // Binary SEC cannot compare independently initialized internal state in
  // 0/1. The state-dependent output is compared on three-valued values
  // instead: no false mismatch on the first cycle, and a proof that no known
  // 0 ever meets a known 1.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.outputsProvedOnUnknownState, 1u);
  EXPECT_TRUE(result.resetUnanchoredSkippedOutputs.empty());
}



TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionReducesClockGateLatchToItsDataInput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_LOW", true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model);

  // The transparent-low latch is a wire when the state samples: only the flop
  // remains as state and its enable is the latch data input.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionOffKeepsClockGateLatchOpaque) {
  const ScopedLatchAbstraction disabled(false);
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_LOW", true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IntegratedClockGateMatchesLatchAndGate) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* gateModel = createIntegratedClockGateModel(primitives);
  auto* latchModel = createLatchModel(primitives, "DLATCH_LOW", true);
  auto* and2Model = createAnd2Model(primitives);
  EXPECT_TRUE(StatefulCellDecomposition::needsDecomposition(gateModel));
  EXPECT_FALSE(StatefulCellDecomposition::needsDecomposition(latchModel));
  EXPECT_FALSE(StatefulCellDecomposition::needsDecomposition(and2Model));
  auto* top0 = createIntegratedClockGateTop(library, "top0", gateModel);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model);
  const size_t libraryCount = db->getLibraries().size();

  // As with the separate latch and AND, the latch is a wire when the flop
  // samples and only the flop remains as state.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());
  // The split only lasts for the extraction.
  EXPECT_EQ(gateModel,
            top0->getInstance(NLName("clock_gate"))->getModel());
  EXPECT_EQ(libraryCount, db->getLibraries().size());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IntegratedClockGateDiffersFromUngatedFlop) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* gateModel = createIntegratedClockGateModel(primitives);
  auto* top0 = createIntegratedClockGateTop(library, "top0", gateModel);
  auto* top1 = createIntegratedClockGateTop(
      library, "top1", gateModel, /*ungated=*/true);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       StatefulCellDecompositionSplitsEachOutputFunction) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  // A library already has the name the split cells go to: another is used.
  NLLibrary::create(db, NLName("kepler_formal_sec_split_cells"));
  auto* cellModel = createMultiOutputFlopModel(primitives);
  ASSERT_TRUE(StatefulCellDecomposition::needsDecomposition(cellModel));
  auto* top = createSingleCellTop(library, "top", cellModel);
  auto* cell = top->getInstance(NLName("cell"));
  const size_t libraryCount = db->getLibraries().size();
  {
    StatefulCellDecomposition split(top);
    EXPECT_EQ(split.getDecomposedInstanceCount(), 1u);
    EXPECT_EQ(db->getLibraries().size(), libraryCount + 2);
    auto* wrapper = cell->getModel();
    ASSERT_NE(wrapper, cellModel);
    ASSERT_NE(wrapper->getInstance(NLName("state")), nullptr);
    // The plain state output is the storage output: it needs no logic.
    EXPECT_EQ(wrapper->getInstance(NLName("Q_logic")), nullptr);

    // Each logic part reads the cell inputs of its function, then the state:
    // the low bits of a truth table row are the inputs, the top bit the state.
    const auto logicTable = [&](const char* output) {
      auto* logic =
          wrapper->getInstance(NLName(std::string(output) + "_logic"));
      return logic == nullptr
          ? SNLTruthTable()
          : SNLDesignModeling::getTruthTable(logic->getModel());
    };
    const auto xorTable = logicTable("X");
    ASSERT_EQ(xorTable.size(), 2u);
    for (size_t row = 0; row < 4; ++row) {
      const bool a = (row & 1) != 0;
      const bool state = (row & 2) != 0;
      EXPECT_EQ(xorTable.bits().bit(row), state != a) << row;
    }
    const auto norTable = logicTable("N");
    ASSERT_EQ(norTable.size(), 3u);
    for (size_t row = 0; row < 8; ++row) {
      const bool a = (row & 1) != 0;
      const bool b = (row & 2) != 0;
      const bool state = (row & 4) != 0;
      EXPECT_EQ(norTable.bits().bit(row), state && !(a || b)) << row;
    }
    const auto constantTable = logicTable("K");
    ASSERT_EQ(constantTable.size(), 1u);
    EXPECT_FALSE(constantTable.bits().bit(0));
    EXPECT_TRUE(constantTable.bits().bit(1));
  }
  // The split only lasts as long as the object.
  EXPECT_EQ(cell->getModel(), cellModel);
  EXPECT_EQ(db->getLibraries().size(), libraryCount);
}

TEST_F(SequentialEquivalenceStrategyTests,
       StatefulCellDecompositionBoundsOutputFunctionInputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* sevenModel = createWideOutputFlopModel(primitives, "DFF_AND6", 6);
  auto* thirteenModel = createWideOutputFlopModel(primitives, "DFF_AND12", 12);
  EXPECT_TRUE(StatefulCellDecomposition::needsDecomposition(sevenModel));
  // Thirteen truth table inputs are over the limit: the cell stays whole.
  EXPECT_FALSE(StatefulCellDecomposition::needsDecomposition(thirteenModel));
  auto* top0 = createSingleCellTop(library, "top0", sevenModel);
  auto* top1 = createSingleCellTop(library, "top1", thirteenModel);

  {
    StatefulCellDecomposition split(top0);
    EXPECT_EQ(split.getDecomposedInstanceCount(), 1u);
    auto* wrapper = top0->getInstance(NLName("cell"))->getModel();
    auto* logic = wrapper->getInstance(NLName("Y_logic"));
    ASSERT_NE(logic, nullptr);
    // Six inputs and the state: one only on the last row.
    const auto table = SNLDesignModeling::getTruthTable(logic->getModel());
    ASSERT_EQ(table.size(), 7u);
    for (size_t row = 0; row < 128; ++row) {
      EXPECT_EQ(table.bits().bit(row), row == 127) << row;
    }
  }
  {
    StatefulCellDecomposition split(top1);
    EXPECT_EQ(split.getDecomposedInstanceCount(), 0u);
    EXPECT_EQ(top1->getInstance(NLName("cell"))->getModel(), thirteenModel);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionKeepsTransparentHighLatchAsNegedgeState) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* top0 = createLatchPipelineTop(library, "top0", latchModel);
  auto* top1 = createLatchPipelineTop(library, "top1", latchModel);

  // Open while the clock is high, the latch closes at the falling edge: it is
  // kept as negative-phase state next to the positive-edge flop.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 2u);
  size_t negedgeStates = 0;
  for (const auto& [key, event] : model0.clockEventByStateKey) {
    negedgeStates += event.phase == ClockPhase::Neg ? 1 : 0;
  }
  EXPECT_EQ(negedgeStates, 1u);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionMakesTransparentHighLatchAWireForFallingEdgeReader) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(library, "top0", latchModel, invModel,
                                          FallingEdgeSource::Latch);
  auto* top1 = createFallingEdgeReaderTop(library, "top1", latchModel, invModel,
                                          FallingEdgeSource::Wire);

  // The flop samples as the latch closes, when the latch still passes its
  // data input: only the flop remains as state and it reads `d` directly.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionFallingEdgeReaderDoesNotSeeHeldLatchValue) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(library, "top0", latchModel, invModel,
                                          FallingEdgeSource::Latch);
  auto* top1 = createFallingEdgeReaderTop(library, "top1", latchModel, invModel,
                                          FallingEdgeSource::Flop);

  // A latch held for the reader would delay `d` by a cycle, as the flop in
  // its place does.
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionLeavesLatchReadOnBothEdgesUnsupported) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(library, "top0", latchModel, invModel,
                                          FallingEdgeSource::Latch,
                                          /*risingReader=*/true);
  auto* top1 = createFallingEdgeReaderTop(library, "top1", latchModel, invModel,
                                          FallingEdgeSource::Latch,
                                          /*risingReader=*/true);

  // The rising-edge flop sees the held value and the falling-edge flop the
  // data input: no single replacement serves both, so both cones are skipped.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  bool readOnBothEdges = false;
  for (const auto& [key, info] : model0.connectivitySkipInfoByKey) {
    readOnBothEdges = readOnBothEdges ||
        info.detail.find("read on both clock edges") != std::string::npos;
  }
  EXPECT_TRUE(readOnBothEdges);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionMakesComplementedHighLatchOutputAWire) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(
      primitives, "DLATCH_HIGH_QN", false, /*withClear=*/false,
      /*withComplement=*/true);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(
      library, "top0", latchModel, invModel, FallingEdgeSource::Latch,
      /*risingReader=*/false, /*complement=*/true);
  auto* top1 = createFallingEdgeReaderTop(
      library, "top1", latchModel, invModel, FallingEdgeSource::Wire,
      /*risingReader=*/false, /*complement=*/true);

  // The falling-edge flop reads the inverted latch output: it sees the
  // inverted data input, and the latch is no state.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionComplementedHighLatchOutputIsNotThePlainOne) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(
      primitives, "DLATCH_HIGH_QN", false, /*withClear=*/false,
      /*withComplement=*/true);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(
      library, "top0", latchModel, invModel, FallingEdgeSource::Latch,
      /*risingReader=*/false, /*complement=*/true);
  auto* top1 = createFallingEdgeReaderTop(
      library, "top1", latchModel, invModel, FallingEdgeSource::Wire);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionLeavesComplementedLatchReadOnBothEdgesUnsupported) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(
      primitives, "DLATCH_HIGH_QN", false, /*withClear=*/false,
      /*withComplement=*/true);
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeReaderTop(
      library, "top0", latchModel, invModel, FallingEdgeSource::Latch,
      /*risingReader=*/true, /*complement=*/true);
  auto* top1 = createFallingEdgeReaderTop(
      library, "top1", latchModel, invModel, FallingEdgeSource::Latch,
      /*risingReader=*/true, /*complement=*/true);

  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  bool readOnBothEdges = false;
  for (const auto& [key, info] : model0.connectivitySkipInfoByKey) {
    readOnBothEdges = readOnBothEdges ||
        info.detail.find("read on both clock edges") != std::string::npos;
  }
  EXPECT_TRUE(readOnBothEdges);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionLeavesCascadedLatchesOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_LOW", true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 =
      createClockGateTop(library, "top0", latchModel, and2Model, /*cascade=*/true);
  auto* top1 =
      createClockGateTop(library, "top1", latchModel, and2Model, /*cascade=*/true);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionIgnoresClearTiedInactive) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel =
      createLatchModel(primitives, "DLATCH_LOW_R", true, /*withClear=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model);

  // The clear is tied to its inactive level, so it can never fire and the
  // latch reduces to its data input exactly like a latch without clear.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionKeepsLatchWithLiveClearOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel =
      createLatchModel(primitives, "DLATCH_LOW_R", true, /*withClear=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model,
                                  /*cascade=*/false, /*clearFromInput=*/true);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model,
                                  /*cascade=*/false, /*clearFromInput=*/true);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchWithUnconnectedClearIsSkippedAsNotConnected) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel =
      createLatchModel(primitives, "DLATCH_LOW_R", true, /*withClear=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model,
                                  /*cascade=*/false, /*clearFromInput=*/false,
                                  /*clearUnconnected=*/true);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model,
                                  /*cascade=*/false, /*clearFromInput=*/false,
                                  /*clearUnconnected=*/true);

  // The clear pin has no net: the latch is a connectivity skip reported as
  // not connected, like an undriven pin, and extraction completes.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_TRUE(std::any_of(
      model0.connectivitySkipInfoByKey.begin(),
      model0.connectivitySkipInfoByKey.end(), [](const auto& entry) {
        return entry.second.origin == ConnectivitySkipOrigin::NoDriver &&
               entry.second.detail.find("not connected") != std::string::npos;
      }));

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionKeepsGatedTransparentLowLatchAsTransparentState) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createLowPhaseGatedLatchTop(
      library, "top0", latchModel, invModel, and2Model, false);
  auto* top1 = createLowPhaseGatedLatchTop(
      library, "top1", latchModel, invModel, and2Model, true);

  // Open while the clock is low and the registered enable is one: the latch
  // is positive-phase state next to the three flops and nothing is opaque.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 4u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());
  EXPECT_EQ(model0.clockEventByStateKey.size(), 4u);
  for (const auto& [key, event] : model0.clockEventByStateKey) {
    EXPECT_TRUE(event.phase == ClockPhase::Pos);
  }

  // The latch-based storage matches a flop updated under the enable whose
  // reader sees `en ? data : q` directly.
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelKeepsLatchWithDataEnableAsTransparentState) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Single);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Single);

  // The enable is a flop output, not a clock phase: the latch stays as state
  // next to the two flops and nothing is opaque.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 3u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelOffKeepsLatchWithDataEnableOpaque) {
  const ScopedDataLatchModel disabled(false);
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Single);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Single);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelResolvesCascadedLatchesInDependencyOrder) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Cascade);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Cascade);

  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 4u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelLeavesLatchesOpenTogetherInALoopOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Loop);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Loop);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionReducesClockGateLatchWithComplementOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_LOW_QN", true,
                                      /*withClear=*/false,
                                      /*withComplement=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createClockGateTop(library, "top0", latchModel, and2Model);
  auto* top1 = createClockGateTop(library, "top1", latchModel, and2Model);

  // Both outputs of the transparent-low latch are wires when the state
  // samples: Q is the data input and QN its complement.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 1u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelKeepsComplementOutputOfDataLatch) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH_QN", false,
                                      /*withClear=*/false,
                                      /*withComplement=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Single);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Single);

  // Q and QN of the data-enabled latch are both state next to the two flops,
  // and QN is the complement of the resolved next value.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 4u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelResolvesCascadedLatchesWithComplementOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH_QN", false,
                                      /*withClear=*/false,
                                      /*withComplement=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Cascade);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Cascade);

  // The second latch reads the first: its value is resolved through the
  // first latch's Q and QN alike.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 6u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 3u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelLeavesLoopedLatchesWithComplementOutputsOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH_QN", false,
                                      /*withClear=*/false,
                                      /*withComplement=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Loop);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Loop);

  // Both latches and their complements leave the state together.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_TRUE(hasOpaqueSkipWithDetail(
      model0, "data-enabled latch in a loop of latches open together"));

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelKeepsDataLatchDrivingAClockOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createLatchClockDriverTop(library, "top0", latchModel, invModel,
                                         and2Model, /*lowPhaseGated=*/false);

  // The latch output reaches a flop clock: it stays opaque rather than
  // becoming state on the global step.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_TRUE(hasOpaqueSkipWithDetail(model0,
                                      "data-enabled latch drives a clock"));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LatchAbstractionKeepsGatedLatchDrivingAClockOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createLatchClockDriverTop(library, "top0", latchModel, invModel,
                                         and2Model, /*lowPhaseGated=*/true);

  // Open while `!clk & en` and driving a flop clock: the gated latch stays
  // opaque too, with its own reason.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_TRUE(hasOpaqueSkipWithDetail(model0, "latch drives a clock"));
  EXPECT_FALSE(hasOpaqueSkipWithDetail(model0, "data-enabled latch"));
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelKeepsDataLatchWithLiveClearOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel =
      createLatchModel(primitives, "DLATCH_HIGH_R", false, /*withClear=*/true);
  auto* and2Model = createAnd2Model(primitives);
  auto* live = createDataLatchTop(library, "top_live", latchModel, and2Model,
                                  DataLatchShape::Single,
                                  /*clearFromInput=*/true);
  auto* tied = createDataLatchTop(library, "top_tied", latchModel, and2Model,
                                  DataLatchShape::Single,
                                  /*clearFromInput=*/false);

  // A clear that can fire keeps the data-enabled latch opaque; tied inactive
  // it is state like a latch without clear.
  const auto liveModel = SequentialDesignModel::extract(live, {}, 0);
  EXPECT_TRUE(hasOpaqueSkipWithDetail(
      liveModel, "latch with clear or preset is not supported"));
  const auto tiedModel = SequentialDesignModel::extract(tied, {}, 0);
  EXPECT_EQ(tiedModel.stateBits.size(), 3u);
  EXPECT_TRUE(tiedModel.connectivitySkipInfoByKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelRewritesNegedgeReadersOfDataLatch) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH", false);
  auto* invModel = createInvModel(primitives);
  auto* and2Model = createAnd2Model(primitives);
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Single,
                                  /*clearFromInput=*/false, invModel,
                                  /*negedgeReader=*/true);
  auto* top1 = createDataLatchTop(library, "top1", latchModel, and2Model,
                                  DataLatchShape::Single,
                                  /*clearFromInput=*/false, invModel,
                                  /*negedgeReader=*/true);

  // The falling-edge flop reads the latch's step value like any other
  // reader: the latch is not open only while the clock is low.
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  EXPECT_EQ(model0.stateBits.size(), 4u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());
  size_t negedgeStates = 0;
  for (const auto& [key, event] : model0.clockEventByStateKey) {
    negedgeStates += event.phase == ClockPhase::Neg ? 1 : 0;
  }
  EXPECT_EQ(negedgeStates, 1u);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(4);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DataLatchModelReportsDiagnosticsWhenEnabled) {
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("PRIMS"));
  auto* latchModel = createLatchModel(primitives, "DLATCH_HIGH_QN", false,
                                      /*withClear=*/false,
                                      /*withComplement=*/true);
  auto* and2Model = createAnd2Model(primitives);
  // The enable flop has a complement output too: its relation is kept while
  // the latch's own is dropped with the latch's substitution.
  auto* flopModel =
      createNamedComplementSequentialModel(primitives, "DFF_QN", "Q", "QN");
  auto* top0 = createDataLatchTop(library, "top0", latchModel, and2Model,
                                  DataLatchShape::Single,
                                  /*clearFromInput=*/false, nullptr,
                                  /*negedgeReader=*/false, flopModel);

  testing::internal::CaptureStderr();
  const auto model0 = SequentialDesignModel::extract(top0, {}, 0);
  const std::string diag = testing::internal::GetCapturedStderr();

  EXPECT_EQ(model0.stateBits.size(), 5u);
  EXPECT_TRUE(model0.connectivitySkipInfoByKey.empty());
  EXPECT_EQ(model0.complementedStateRelations.size(), 1u);
  // Q and QN of the latch are two data-enabled latch values and two wires.
  EXPECT_NE(diag.find("SEC diag: data-enabled latches=2 rewritten_readers="),
            std::string::npos)
      << diag;
  EXPECT_NE(diag.find("SEC diag: latch abstraction wires=2 stale_references="),
            std::string::npos)
      << diag;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTreatsReadOnlyMemoryAsCombinational) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  // Five 3-bit rows in a 3-bit address space, one read port, no write port.
  auto* rom = NLDB0::getOrCreateMemory({3, 5, 3, 1, 0});
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName("top"));
  auto* instance = SNLInstance::create(top, rom, NLName("rom0"));
  SNLInstParameter::create(instance, rom->getParameter(NLName("INIT_ENABLE")),
                           "1");
  SNLInstParameter::create(instance, rom->getParameter(NLName("INIT")),
                           "15'h61d5");
  for (auto* modelTerm : rom->getBusTerms()) {
    auto* topTerm = SNLBusTerm::create(
        top, modelTerm->getDirection(), modelTerm->getMSB(),
        modelTerm->getLSB(), modelTerm->getName());
    auto* net = SNLBusNet::create(
        top, modelTerm->getMSB(), modelTerm->getLSB(),
        NLName(modelTerm->getName().getString() + "_net"));
    for (int bit = modelTerm->getLSB(); bit <= modelTerm->getMSB(); ++bit) {
      topTerm->getBit(bit)->setNet(net->getBit(bit));
      instance->getInstTerm(modelTerm->getBit(bit))->setNet(net->getBit(bit));
    }
  }

  // A read-only memory holds no state: its read data is combinational.
  const auto model = SequentialDesignModel::extract(top, {}, 0);
  EXPECT_TRUE(model.stateBits.empty());
  EXPECT_EQ(model.observedOutputs.size(), 3u);
  EXPECT_TRUE(model.connectivitySkipInfoByKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractGatesMemoryWritesByTheirClock) {
  // A two-word memory whose write clock is `clk & en_q`, `!clk & en_q` or
  // plain `clk`; `en_q` is a register, so it is state and not a clock.
  enum class WriteClock { Plain, GatedHigh, GatedLow };
  for (const auto writeClock :
       {WriteClock::Plain, WriteClock::GatedHigh, WriteClock::GatedLow}) {
    SCOPED_TRACE(static_cast<int>(writeClock));
    NLUniverse::create();
    auto* db = NLDB::create(NLUniverse::get());
    auto* primitives =
        NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
    auto* library = NLLibrary::create(db, NLName("LIB"));
    auto* and2Model = createAnd2Model(primitives);
    auto* invModel = createInvModel(primitives);
    // One bit wide, two words, one read port and one write port.
    auto* memoryModel = NLDB0::getOrCreateMemory({1, 2, 1, 1, 1});
    auto* top =
        SNLDesign::create(library, SNLDesign::Type::Standard, NLName("top"));
    auto* memory = SNLInstance::create(top, memoryModel, NLName("mem0"));
    for (auto* modelTerm : memoryModel->getBusTerms()) {
      auto* topTerm = SNLBusTerm::create(
          top, modelTerm->getDirection(), modelTerm->getMSB(),
          modelTerm->getLSB(), modelTerm->getName());
      auto* net = SNLBusNet::create(
          top, modelTerm->getMSB(), modelTerm->getLSB(),
          NLName(modelTerm->getName().getString() + "_net"));
      for (int bit = modelTerm->getLSB(); bit <= modelTerm->getMSB(); ++bit) {
        topTerm->getBit(bit)->setNet(net->getBit(bit));
        memory->getInstTerm(modelTerm->getBit(bit))->setNet(net->getBit(bit));
      }
    }
    auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
    auto* netEnable = SNLScalarNet::create(top, NLName("net_en"));
    auto* netEnableQ = SNLScalarNet::create(top, NLName("net_en_q"));
    auto* netGated = SNLScalarNet::create(top, NLName("net_gclk"));
    SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"))
        ->setNet(netClock);
    SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"))
        ->setNet(netEnable);
    auto* enableFlop = SNLInstance::create(top, NLDB0::getDFF(), NLName("ff_en"));
    enableFlop->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
    enableFlop->getInstTerm(NLDB0::getDFFData())->setNet(netEnable);
    enableFlop->getInstTerm(NLDB0::getDFFOutput())->setNet(netEnableQ);
    SNLScalarNet* gateClock = netClock;
    if (writeClock == WriteClock::GatedLow) {
      gateClock = SNLScalarNet::create(top, NLName("net_clk_n"));
      auto* inverter = SNLInstance::create(top, invModel, NLName("clock_inv"));
      inverter->getInstTerm(invModel->getScalarTerm(NLName("A")))->setNet(netClock);
      inverter->getInstTerm(invModel->getScalarTerm(NLName("Y")))->setNet(gateClock);
    }
    auto* gate = SNLInstance::create(top, and2Model, NLName("clock_gate_and"));
    gate->getInstTerm(and2Model->getScalarTerm(NLName("A")))->setNet(gateClock);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("B")))->setNet(netEnableQ);
    gate->getInstTerm(and2Model->getScalarTerm(NLName("Y")))->setNet(netGated);
    memory->getInstTerm(NLDB0::getMemoryClock(memoryModel))
        ->setNet(writeClock == WriteClock::Plain ? netClock : netGated);

    const auto model = SequentialDesignModel::extract(top, {}, 0);
    EXPECT_FALSE(model.hasUnsupportedFeatures());
    std::optional<size_t> enableVar;
    std::optional<SignalKey> writtenCell;
    for (const auto& stateKey : model.stateBits) {
      const auto& name = model.displayNameByKey.at(stateKey);
      if (name.find("ff_en") != std::string::npos) {
        enableVar = model.inputVarByKey.at(stateKey);
      } else if (name.find(".__MEM_CELL[1][0]") != std::string::npos) {
        writtenCell = stateKey;
      }
    }
    ASSERT_TRUE(enableVar.has_value());
    ASSERT_TRUE(writtenCell.has_value());
    const size_t cellVar = model.inputVarByKey.at(*writtenCell);
    const auto* next = model.nextStateExprByStateKey.at(*writtenCell);
    const auto support = next->getSupportVars();
    // The clock itself never reaches a transition.
    for (const auto carrierVar : model.clockCarrierVarIDs) {
      EXPECT_EQ(support.count(carrierVar), 0u);
    }
    EXPECT_EQ(support.count(*enableVar),
              writeClock == WriteClock::Plain ? 0u : 1u);
    // A write of 1 to word 1, which holds 0: every other signal is 1.
    std::unordered_map<size_t, bool> write;
    for (const auto varID : support) {
      write[varID] = true;
    }
    write[cellVar] = false;
    write[*enableVar] = true;
    EXPECT_TRUE(next->evaluate(write));
    // Without a clock edge the word holds.
    write[*enableVar] = false;
    EXPECT_EQ(next->evaluate(write), writeClock == WriteClock::Plain);
    // The next netlist starts from nothing, as the next test does.
    TearDown();
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRecordsOutputNetNamesOnlyForNamedNets) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library = NLLibrary::create(db, NLName("LIB"));
  auto* named = createDffTop(library, "named", nullptr, false, false, "in",
                             "out", "ff0");
  auto* anonymous =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName("anonymous"));
  auto* topIn =
      SNLScalarTerm::create(anonymous, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(anonymous, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut =
      SNLScalarTerm::create(anonymous, SNLTerm::Direction::Output, NLName("out"));
  auto* netIn = SNLScalarNet::create(anonymous, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(anonymous, NLName("net_clk"));
  // The state output net has no name.
  auto* netQ = SNLScalarNet::create(anonymous);
  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topOut->setNet(netQ);
  auto* ff = SNLInstance::create(anonymous, NLDB0::getDFF(), NLName("ff0"));
  ff->getInstTerm(NLDB0::getDFFClock())->setNet(netClock);
  ff->getInstTerm(NLDB0::getDFFData())->setNet(netIn);
  ff->getInstTerm(NLDB0::getDFFOutput())->setNet(netQ);

  const auto namedModel = SequentialDesignModel::extract(named, {}, 0);
  ASSERT_EQ(namedModel.stateBits.size(), 1u);
  EXPECT_EQ(namedModel.outputNetNameByKey.at(namedModel.stateBits.front()),
            "net_q");

  const auto anonymousModel = SequentialDesignModel::extract(anonymous, {}, 0);
  ASSERT_EQ(anonymousModel.stateBits.size(), 1u);
  EXPECT_EQ(anonymousModel.outputNetNameByKey.find(
                anonymousModel.stateBits.front()),
            anonymousModel.outputNetNameByKey.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelMemoSubstitutionReturnsRootWithoutReplacements) {
  BoolExpr* root = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));
  std::unordered_map<BoolExpr*, BoolExpr*> memo;

  EXPECT_EQ(substituteBoolExprVariableExpressions(root, {}, memo), root);
  EXPECT_EQ(substituteBoolExprVariableExpressions(
                nullptr, {{2, BoolExpr::Var(9)}}, memo),
            nullptr);
  EXPECT_TRUE(memo.empty());

  BoolExpr* substituted =
      substituteBoolExprVariableExpressions(root, {{2, BoolExpr::Var(9)}}, memo);
  ASSERT_NE(substituted, nullptr);
  EXPECT_NE(substituted, root);
  EXPECT_FALSE(memo.empty());
  EXPECT_EQ(substituted->evaluate({{3, true}, {9, true}}),
            root->evaluate({{2, true}, {3, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolFormulaImplicationProvesCommutedConeUnderStateEquality) {
  BoolExpr* stateEquality = makeEqualityExpr(BoolExpr::Var(2), BoolExpr::Var(4));
  BoolExpr* outputEquality = makeEqualityExpr(
      BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3)),
      BoolExpr::And(BoolExpr::Var(3), BoolExpr::Var(4)));
  BoolExpr* unrelatedEquality =
      makeEqualityExpr(BoolExpr::Var(2), BoolExpr::Var(3));

  EXPECT_TRUE(boolFormulaImplies(
      stateEquality,
      outputEquality,
      KEPLER_FORMAL::Config::getSolverType()));
  EXPECT_FALSE(boolFormulaImplies(
      stateEquality,
      unrelatedEquality,
      KEPLER_FORMAL::Config::getSolverType()));
}


TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprRemapThrowsOnMissingVariableMapping) {
  auto* expr = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));

  EXPECT_THROW(
      static_cast<void>(remapBoolExprVariables(expr, {{2, 10}})),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprHelpersCoverNullXorAndInvalidOperators) {
  EXPECT_EQ(remapBoolExprVariables(nullptr, {}), nullptr);
  EXPECT_EQ(substituteBoolExprVariables(nullptr, {}), nullptr);
  EXPECT_FALSE(isBoolFormulaSatisfiable(
      nullptr, KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_FALSE(isBoolFormulaSatisfiable(
      BoolExpr::createFalse(), KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_TRUE(isBoolFormulaSatisfiable(
      BoolExpr::createTrue(), KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_FALSE(boolFormulaImplies(
      BoolExpr::createTrue(), nullptr, KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_TRUE(boolFormulaImplies(
      BoolExpr::createFalse(),
      BoolExpr::Var(2),
      KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_TRUE(boolFormulaImplies(
      BoolExpr::Var(2),
      BoolExpr::createTrue(),
      KEPLER_FORMAL::Config::SolverType::KISSAT));

  BoolExpr invalid;
  EXPECT_THROW(
      static_cast<void>(remapBoolExprVariables(&invalid, {})),
      std::runtime_error);

  auto* xorExpr = BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(3));
  auto* substituted =
      substituteBoolExprVariables(xorExpr, {{2, true}, {3, false}});
  EXPECT_TRUE(substituted->evaluate({}));

  KEPLER_FORMAL::BoolExprCache::Key rawAndWithFalse{
      KEPLER_FORMAL::Op::AND, 0, BoolExpr::createFalse(), BoolExpr::Var(4)};
  EXPECT_FALSE(isBoolFormulaSatisfiable(
      KEPLER_FORMAL::BoolExprCache::getExpression(rawAndWithFalse),
      KEPLER_FORMAL::Config::SolverType::KISSAT));

  EXPECT_THROW(
      static_cast<void>(substituteBoolExprVariables(&invalid, {})),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprSubstitutionRewritesAssignedVariablesAndKeepsOthers) {
  auto* expr = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Not(BoolExpr::Var(3)));
  auto* substituted = substituteBoolExprVariables(expr, {{2, true}, {3, false}});

  EXPECT_TRUE(substituted->evaluate({}));
  EXPECT_EQ(substituted->getOp(), KEPLER_FORMAL::Op::VAR);
  EXPECT_EQ(substituted->getId(), 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprSubstitutionPreservesUnchangedBootstrapCones) {
  auto* preservedDataCone =
      BoolExpr::And(BoolExpr::Var(2), BoolExpr::Not(BoolExpr::Var(3)));
  auto* expr = BoolExpr::Or(preservedDataCone, BoolExpr::Var(4));

  // Reset/bootstrap specialization may visit large ASIC data cones with an
  // assignment frontier that does not touch them. Keeping those nodes by pointer
  // prevents a runtime regression where BlackParrot rebuilt equivalent cones.
  EXPECT_EQ(substituteBoolExprVariables(expr, {{99, true}}), expr);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SatEncodingHelpersCoverConstantCachingAndErrorBranches) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  FrameVariableStore variables(solver, {2, 3}, 2);

  EXPECT_THROW(
      static_cast<void>(variables.getLiteral(99, 0)),
      std::runtime_error);
  EXPECT_THROW(
      static_cast<void>(variables.makeLeafLits(3)),
      std::runtime_error);

  FrameFormulaEncoder encoder(solver, variables.makeLeafLits(0));
  EXPECT_THROW(static_cast<void>(encoder.encode(nullptr)), std::invalid_argument);
  EXPECT_THROW(
      static_cast<void>(encoder.encode(BoolExpr::Var(99))),
      std::runtime_error);

  BoolExpr invalid;
  EXPECT_THROW(static_cast<void>(encoder.encode(&invalid)), std::runtime_error);

  const int trueLit = encoder.encode(BoolExpr::createTrue());
  EXPECT_EQ(trueLit, encoder.encode(BoolExpr::createTrue()));

  addSimplePathConstraint(solver, variables, {}, 2);
}

TEST_F(SequentialEquivalenceStrategyTests, SatEncodingFlatCacheGrows) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  std::unordered_map<size_t, int> leafLits;
  leafLits.emplace(2, solver.newVar() + 2);
  leafLits.emplace(3, solver.newVar() + 2);

  BoolExpr* expr = BoolExpr::Var(2);
  for (size_t index = 0; index < 1500; ++index) {
    expr = BoolExpr::Xor(expr, BoolExpr::Var(3));
  }

  FrameFormulaEncoder encoder(solver, std::move(leafLits));
  EXPECT_NE(encoder.encode(expr), 0);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SatEncodingCachedPostorderMatchesNormalDagEncoding) {
  constexpr size_t a = 2;
  constexpr size_t b = 3;
  constexpr size_t c = 4;
  constexpr size_t state = 5;
  constexpr size_t secondState = 6;
  BoolExpr* shared = BoolExpr::And(BoolExpr::Var(a), BoolExpr::Var(b));
  BoolExpr* transition =
      BoolExpr::Or(shared, BoolExpr::Xor(shared, BoolExpr::Var(c)));
  KInductionProblem problem;
  problem.state0Symbols = {state, secondState};
  problem.inputSymbols = {a, b, c};
  problem.allSymbols = {a, b, c, state, secondState};
  problem.transitions0 = {{state, transition}, {secondState, transition}};

  const TransitionExprResolver resolver(problem);
  const std::vector<BoolExpr*>& postorder = resolver.encodingPostorder(state);
  EXPECT_EQ(postorder,
            (std::vector<BoolExpr*>{BoolExpr::Var(a), BoolExpr::Var(b), shared,
                                    BoolExpr::Var(c), transition->getRight(),
                                    transition}));
  EXPECT_EQ(&postorder, &resolver.encodingPostorder(state));
  EXPECT_EQ(&postorder, &resolver.encodingPostorder(secondState));

  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  FrameVariableStore variables(solver, {a, b, c}, 1);
  const auto leafLits = variables.makeLeafLits(0);
  FrameFormulaEncoder normalEncoder(solver, leafLits);
  FrameFormulaEncoder plannedEncoder(solver, leafLits);
  const int normalRoot = normalEncoder.encode(transition);
  const int plannedRoot = plannedEncoder.encode(transition, postorder);

  // Both encoders share the same leaves but allocate independent Tseitin
  // literals. Opposite root assumptions must therefore be UNSAT in both
  // directions, proving that the cached traversal changes preparation only.
  EXPECT_EQ(solver.solveWithAssumptionsStatus({normalRoot, -plannedRoot}),
            SATSolverWrapper::SolveStatus::Unsat);
  EXPECT_EQ(solver.solveWithAssumptionsStatus({-normalRoot, plannedRoot}),
            SATSolverWrapper::SolveStatus::Unsat);

  SATSolverWrapper invalidSolver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  FrameVariableStore invalidVariables(invalidSolver, {a, b, c}, 1);
  FrameFormulaEncoder invalidEncoder(invalidSolver,
                                     invalidVariables.makeLeafLits(0));
  EXPECT_THROW(
      static_cast<void>(invalidEncoder.encode(transition, {transition})),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SatEncodingHonorsLargeHintedFrameFormulaReserve) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  std::unordered_map<size_t, int> leafLits;
  leafLits.emplace(2, solver.newVar() + 2);
  leafLits.emplace(3, solver.newVar() + 2);

  BoolExpr* expr = BoolExpr::Var(2);
  constexpr size_t kDepthAboveOldSolverReserve = 70000;
  for (size_t index = 0; index < kDepthAboveOldSolverReserve; ++index) {
    expr = BoolExpr::Xor(expr, BoolExpr::Var(3));
  }

  // BP-sized strict KI frames provide an exact transition-DAG hint. Encoding a
  // cone above the old 64K solver reserve keeps this optimization covered
  // without changing any Tseitin clauses or SAT result.
  FrameFormulaEncoder encoder(
      solver, std::move(leafLits), kDepthAboveOldSolverReserve + 1);
  EXPECT_NE(encoder.encode(expr), 0);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SatSolverWrapperGetLiteralValueHandlesConstantsUnknownModelsAndErrors) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::GLUCOSE);
  const int symbol = solver.newVar() + 2;
  EXPECT_TRUE(solver.solve());

  EXPECT_FALSE(solver.getLiteralValue(0));
  EXPECT_TRUE(solver.getLiteralValue(1));
  EXPECT_FALSE(solver.getLiteralValue(symbol));
  EXPECT_THROW(static_cast<void>(solver.getLiteralValue(-1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KissatResourceLimitedSolveReportsUnknownInsteadOfUnsat) {
  SATSolverWrapper limitedSolver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  limitedSolver.configureForSecResetExpressionProof();
  const int x = limitedSolver.newVar() + 2;
  const int y = limitedSolver.newVar() + 2;
  limitedSolver.addClause({x, y});
  limitedSolver.addClause({-x, y});

  // Optional PDR shortcuts may cap Kissat work. A limit hit must be observable
  // as UNKNOWN so callers do not accidentally learn a bogus UNSAT cube.
  EXPECT_EQ(
      limitedSolver.solveWithKissatResourceLimits(
          std::numeric_limits<unsigned>::max(),
          /*decisionLimit=*/0),
      SATSolverWrapper::SolveStatus::Unknown);

  SATSolverWrapper unboundedSolver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  unboundedSolver.configureForSecResetExpressionProof();
  const int ux = unboundedSolver.newVar() + 2;
  const int uy = unboundedSolver.newVar() + 2;
  unboundedSolver.addClause({ux, uy});
  unboundedSolver.addClause({-ux, uy});
  EXPECT_EQ(unboundedSolver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalResourceLimitedSolveReportsUnknownOnDecisionBudget) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.configureForSecPdrQuery();
  const int x = solver.newVar() + 2;
  const int y = solver.newVar() + 2;
  solver.addClause({x, y});
  solver.addClause({-x, y});

  // Dual-rail PDR bad-cube repair can be decision-heavy without quickly
  // generating conflicts. The generic limit wrapper must expose a decision-cap
  // hit as UNKNOWN so callers skip the residual output instead of waiting.
  EXPECT_EQ(
      solver.solveWithResourceLimits(
          std::numeric_limits<unsigned>::max(),
          /*decisionLimit=*/0),
      SATSolverWrapper::SolveStatus::Unknown);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalCumulativeBudgetLeavesExactQueriesUnboundedAndAssumptionsLocal) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.configureForSecPdrQuery();
  const int x = solver.newVar() + 2;
  solver.addClause({x});

  SATSolverWrapper::CadicalWorkBudget budget(
      /*conflictLimit=*/0,
      /*decisionLimit=*/0,
      /*tickLimit=*/0);
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
    // Exact Init queries do not opt into the output budget and must retain a
    // definite result even after property-local SAT work is exhausted.
    EXPECT_EQ(
        solver.solveWithAssumptionsStatus({-x}),
        SATSolverWrapper::SolveStatus::Unsat);
    EXPECT_EQ(budget.conflictsUsed(), 0u);
    EXPECT_EQ(budget.decisionsUsed(), 0u);
    EXPECT_EQ(budget.ticksUsed(), 0u);
    // The bounded query returns before enqueueing its assumption.
    EXPECT_EQ(
        solver.solveWithAssumptionsStatus(
            {-x},
            /*conflictLimit=*/100,
            /*propagationLimit=*/100),
        SATSolverWrapper::SolveStatus::Unknown);
  }

  EXPECT_TRUE(budget.exhausted());
  SATSolverWrapper::CadicalWorkBudget nextOutputBudget(
      /*conflictLimit=*/100,
      /*decisionLimit=*/100,
      /*tickLimit=*/100);
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(nextOutputBudget);
    EXPECT_EQ(
        solver.solveWithAssumptionsStatus(
            {x},
            /*conflictLimit=*/100,
            /*propagationLimit=*/100),
        SATSolverWrapper::SolveStatus::Sat);
  }
  EXPECT_FALSE(nextOutputBudget.exhausted());
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalCumulativeBudgetChargesActualWorkAcrossSolverInstances) {
  SATSolverWrapper firstSolver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  firstSolver.configureForSecPdrQuery();
  const int x = firstSolver.newVar() + 2;
  const int y = firstSolver.newVar() + 2;
  firstSolver.addClause({x, y});
  firstSolver.addClause({-x, y});

  SATSolverWrapper secondSolver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  secondSolver.configureForSecPdrQuery();
  const int secondX = secondSolver.newVar() + 2;
  secondSolver.addClause({secondX});

  SATSolverWrapper::CadicalWorkBudget budget(
      /*conflictLimit=*/100,
      /*decisionLimit=*/1,
      /*tickLimit=*/100);
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
    EXPECT_EQ(
        firstSolver.solveWithResourceLimits(
            /*conflictLimit=*/100,
            /*decisionLimit=*/100),
        SATSolverWrapper::SolveStatus::Unknown);
    EXPECT_EQ(budget.decisionsUsed(), 1u);
    EXPECT_TRUE(budget.exhausted());
    // A different incremental solver still belongs to the same output.
    EXPECT_EQ(
        secondSolver.solveWithResourceLimits(
            /*conflictLimit=*/100,
            /*decisionLimit=*/100),
        SATSolverWrapper::SolveStatus::Unknown);
  }

  EXPECT_EQ(secondSolver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalCumulativeBudgetBoundsPropagationHeavyWorkWithTicks) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.configureForSecPdrQuery();
  const int x = solver.newVar() + 2;
  const int y = solver.newVar() + 2;
  solver.addClause({x, y});
  solver.addClause({-x, y});

  SATSolverWrapper::CadicalWorkBudget budget(
      /*conflictLimit=*/100,
      /*decisionLimit=*/100,
      /*tickLimit=*/1);
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
    EXPECT_EQ(
        solver.solveWithResourceLimits(
            /*conflictLimit=*/100,
            /*decisionLimit=*/100),
        SATSolverWrapper::SolveStatus::Unknown);
  }

  EXPECT_EQ(budget.ticksUsed(), 1u);
  EXPECT_TRUE(budget.exhausted());
  EXPECT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalAssumptionTickLimitReturnsUnknownWithoutLeakingAssumptions) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.configureForSecPdrQuery();
  const int x = solver.newVar() + 2;
  const int y = solver.newVar() + 2;
  solver.addClause({x, y});
  solver.addClause({-x, y});

  EXPECT_EQ(
      solver.solveWithAssumptionsStatus(
          {-y},
          /*conflictLimit=*/100,
          /*propagationLimit=*/100,
          /*tickLimit=*/0),
      SATSolverWrapper::SolveStatus::Unknown);
  // UNKNOWN clears the bounded query's assumptions and resets all limits on
  // the following exact call.
  EXPECT_EQ(
      solver.solveWithAssumptionsStatus({-y}),
      SATSolverWrapper::SolveStatus::Unsat);
  EXPECT_EQ(
      solver.solveWithAssumptionsStatus({y}),
      SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalReservedVariablesCostNoDecisions) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  // Six queens on a 6x6 board.
  constexpr int size = 6;
  std::vector<int> queens;
  for (int square = 0; square < size * size; ++square) {
    queens.push_back(solver.newVar() + 2);
  }
  // The hint of a formula encoder, far above what it creates afterwards.
  solver.reserveAdditionalVars(100000);
  for (int row = 0; row < size; ++row) {
    solver.addClause(std::vector<int>(queens.begin() + row * size,
                                      queens.begin() + (row + 1) * size));
  }
  for (int first = 0; first < size * size; ++first) {
    for (int second = first + 1; second < size * size; ++second) {
      const int rows = second / size - first / size;
      const int columns = std::abs(second % size - first % size);
      if (rows == 0 || columns == 0 || rows == columns) {
        solver.addClause({-queens[first], -queens[second]});
      }
    }
  }

  ASSERT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);

  // A second solution takes a real search, of a few decisions.
  std::vector<int> otherSolution;
  for (const int queen : queens) {
    otherSolution.push_back(solver.getLiteralValue(queen) ? -queen : queen);
  }
  solver.addClause(otherSolution);
  EXPECT_EQ(solver.solveWithResourceLimits(
                /*conflictLimit=*/10000,
                /*decisionLimit=*/10000),
            SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalModelStaysReadableWhileVariablesAreCreated) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  const int x = solver.newVar() + 2;
  const int y = solver.newVar() + 2;
  solver.addClause({x});
  solver.addClause({-x, -y});
  ASSERT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);

  int created = 0;
  for (int count = 0; count < 10000; ++count) {
    created = solver.newVar() + 2;
  }
  EXPECT_TRUE(solver.getLiteralValue(x));
  EXPECT_FALSE(solver.getLiteralValue(y));
  // Nothing constrains the new variable yet.
  EXPECT_NE(solver.getLiteralValue(created), solver.getLiteralValue(-created));

  solver.addClause({created});
  ASSERT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Sat);
  EXPECT_TRUE(solver.getLiteralValue(created));
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalVariablesStayApartFromTheSolversOwn) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  // Nine pigeons in eight holes when `active` holds. CaDiCaL shortens the many
  // pairwise clauses with variables that it numbers after the declared ones.
  constexpr int pigeons = 9;
  constexpr int holes = 8;
  const int active = solver.newVar() + 2;
  std::vector<std::vector<int>> in(pigeons);
  for (auto& pigeon : in) {
    std::vector<int> somewhere{-active};
    for (int hole = 0; hole < holes; ++hole) {
      pigeon.push_back(solver.newVar() + 2);
      somewhere.push_back(pigeon.back());
    }
    solver.addClause(somewhere);
  }
  for (int hole = 0; hole < holes; ++hole) {
    for (int first = 0; first < pigeons; ++first) {
      for (int second = first + 1; second < pigeons; ++second) {
        solver.addClause({-in[first][hole], -in[second][hole]});
      }
    }
  }
  ASSERT_EQ(solver.solveWithAssumptionsStatus({active}),
            SATSolverWrapper::SolveStatus::Unsat);

  // New variables are free of everything above.
  const int x = solver.newVar() + 2;
  const int y = solver.newVar() + 2;
  solver.addClause({x, y});
  for (const auto& [assumed, implied] : {std::pair{-x, y}, std::pair{-y, x}}) {
    ASSERT_EQ(solver.solveWithAssumptionsStatus({assumed}),
              SATSolverWrapper::SolveStatus::Sat);
    EXPECT_TRUE(solver.getLiteralValue(implied));
  }
  EXPECT_EQ(solver.solveWithAssumptionsStatus({-x, -y}),
            SATSolverWrapper::SolveStatus::Unsat);
  EXPECT_EQ(solver.failedAssumptions(), (std::vector<int>{-x, -y}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalAssumptionQueriesDoNotPersistAssumptions) {
  EXPECT_EQ(
      SATSolverWrapper::assumptionSolverTypeFor(
          KEPLER_FORMAL::Config::SolverType::KISSAT),
      KEPLER_FORMAL::Config::SolverType::CADICAL);

  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.configureForSecPdrQuery();
  const int x = solver.newVar() + 2;
  solver.addClause({x});

  // PDR reuses one CaDiCaL context while changing only the target cube. A
  // failed target assumption must not become a permanent unit clause.
  EXPECT_EQ(
      solver.solveWithAssumptionsStatus({-x}),
      SATSolverWrapper::SolveStatus::Unsat);
  EXPECT_EQ(solver.failedAssumptions(), std::vector<int>{-x});
  EXPECT_EQ(
      solver.solveWithAssumptionsStatus({}),
      SATSolverWrapper::SolveStatus::Sat);
  EXPECT_EQ(
      solver.solveWithAssumptionsStatus({x}),
      SATSolverWrapper::SolveStatus::Sat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CadicalCraigInterpolationReturnsProofDerivedGlobalClause) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  solver.enableCraigInterpolation();
  solver.setCraigVariablePartition(
      SATSolverWrapper::CraigVariablePartition::Global);
  const int shared = solver.newVar() + 2;

  solver.setCraigClausePartition(
      SATSolverWrapper::CraigClausePartition::A);
  solver.addClause({-shared});
  solver.setCraigClausePartition(
      SATSolverWrapper::CraigClausePartition::B);
  solver.addClause({shared});

  ASSERT_EQ(
      solver.solveStatus(), SATSolverWrapper::SolveStatus::Unsat);
  const auto interpolant = solver.createCraigInterpolant();
  EXPECT_EQ(
      interpolant.type,
      SATSolverWrapper::CraigInterpolantCnf::Type::Normal);
  EXPECT_EQ(interpolant.clauses, std::vector<std::vector<int>>{{-shared}});
}

TEST_F(SequentialEquivalenceStrategyTests,
       KissatLargeSecConeProofProfileRemainsUsable) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  solver.configureForSecConeProof(/*coneSymbols=*/32768);
  const int x = solver.newVar() + 2;
  solver.addClause({x});
  solver.addClause({-x});

  // The medium-large SEC profile disables expensive speculative preprocessing.
  // Keep a direct regression guard that the selected Kissat options remain
  // compatible with the embedded solver used by CMake/Bazel.
  EXPECT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Unsat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KissatDualRailMediumConeProofProfileRemainsUsable) {
  SATSolverWrapper solver(KEPLER_FORMAL::Config::SolverType::KISSAT);
  solver.configureForSecDualRailConeProof(/*coneSymbols=*/4096);
  const int x = solver.newVar() + 2;
  solver.addClause({x});
  solver.addClause({-x});

  // Dynamic-node dual-rail KI reaches medium-sized rail cones that are too
  // small for the generic large-cone cutoff but still suffer from speculative
  // Kissat preprocessing.  The dual-rail profile must remain a valid UNSAT
  // proof path.
  EXPECT_EQ(solver.solveStatus(), SATSolverWrapper::SolveStatus::Unsat);

  SATSolverWrapper cadicalSolver(KEPLER_FORMAL::Config::SolverType::CADICAL);
  cadicalSolver.configureForSecDualRailConeProof(/*coneSymbols=*/4096);
  const int y = cadicalSolver.newVar() + 2;
  cadicalSolver.addClause({y});
  cadicalSolver.addClause({-y});
  EXPECT_EQ(cadicalSolver.solveStatus(), SATSolverWrapper::SolveStatus::Unsat);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseValidationKeepsRequestedSolverAndUsesFastLocalProfile) {
  KInductionProblem problem;

  // KI base-case queries are one-shot validation probes, not incremental
  // assumption queries. Keep the selected solver for these BMC checks, but use
  // the fast local profile for embedded CDCL solvers so ASIC-sized SEC cases do
  // not spend minutes in standalone preprocessing.
  EXPECT_EQ(baseCaseValidationSolverType(
                problem, KEPLER_FORMAL::Config::SolverType::KISSAT),
            KEPLER_FORMAL::Config::SolverType::KISSAT);
  EXPECT_EQ(baseCaseValidationSolverType(
                problem, KEPLER_FORMAL::Config::SolverType::CADICAL),
            KEPLER_FORMAL::Config::SolverType::CADICAL);
  EXPECT_EQ(baseCaseValidationSolverType(
                problem, KEPLER_FORMAL::Config::SolverType::GLUCOSE),
            KEPLER_FORMAL::Config::SolverType::GLUCOSE);
  EXPECT_TRUE(baseCaseValidationUsesLocalQueryProfile(
      KEPLER_FORMAL::Config::SolverType::KISSAT));
  EXPECT_TRUE(baseCaseValidationUsesLocalQueryProfile(
      KEPLER_FORMAL::Config::SolverType::CADICAL));
  EXPECT_FALSE(baseCaseValidationUsesLocalQueryProfile(
      KEPLER_FORMAL::Config::SolverType::GLUCOSE));
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverFindsCombinationalCounterexampleAtFrameZero) {
  KInductionProblem problem;
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2};
  problem.allSymbols = {2};
  problem.observedOutputExprs0 = {BoolExpr::Var(2)};
  problem.observedOutputExprs1 = {BoolExpr::Not(BoolExpr::Var(2))};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0);

  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 0u);
  ASSERT_EQ(witness->inputTrace.size(), 1u);
  EXPECT_EQ(witness->inputTrace[0].frame, 0u);
  ASSERT_EQ(witness->outputMismatches.size(), 1u);
  EXPECT_EQ(witness->outputMismatches[0].signal, "out");
}

TEST_F(SequentialEquivalenceStrategyTests,
       LocalBaseCaseCachePreservesBatchedNewestFrontierWitness) {
  KInductionProblem problem;
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"stable", "out"};
  problem.usesDualRailStateEncoding = true;
  problem.inputSymbols = {2};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.observedOutputExprs0 = {BoolExpr::createFalse(), BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse(), BoolExpr::Var(4)};
  // This cache fixture uses binary-valued rails for its modeled outputs.
  problem.dualRailObservedOutputs0 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::Var(3), BoolExpr::Not(BoolExpr::Var(3))}};
  problem.dualRailObservedOutputs1 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::Var(4), BoolExpr::Not(BoolExpr::Var(4))}};
  problem.transitions0 = {{3, BoolExpr::Var(2)}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.property = BoolExpr::And(
      makeEqualityExpr(
          problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]),
      makeEqualityExpr(
          problem.observedOutputExprs0[1], problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const auto cache = makeImcBaseCounterexampleCache(problem);
  const auto kiCache = makeKInductionBaseCounterexampleCache(problem);

  // KI and IMC reuse this cache while sweeping depths and while localizing a
  // dual-rail residual output batch. Depth 0 is still before the
  // observation-only bad frontier, while depth 1 must match the public base
  // validator's witness.
  EXPECT_FALSE(findImcBaseCounterexampleAtFrontier(
      *cache, KEPLER_FORMAL::Config::SolverType::KISSAT, 0));
  EXPECT_FALSE(findBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0));
  const auto cachedWitness = findImcBaseCounterexampleAtFrontier(
      *cache, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);
  const auto kiCachedWitness = findKInductionBaseCounterexampleAtFrontier(
      *kiCache, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);
  const auto uncachedWitness = findBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  ASSERT_TRUE(cachedWitness.has_value());
  ASSERT_TRUE(kiCachedWitness.has_value());
  ASSERT_TRUE(uncachedWitness.has_value());
  EXPECT_EQ(cachedWitness->badFrame, uncachedWitness->badFrame);
  EXPECT_EQ(kiCachedWitness->badFrame, uncachedWitness->badFrame);
  ASSERT_EQ(cachedWitness->outputMismatches.size(), 1u);
  ASSERT_EQ(kiCachedWitness->outputMismatches.size(), 1u);
  ASSERT_EQ(uncachedWitness->outputMismatches.size(), 1u);
  EXPECT_EQ(cachedWitness->outputMismatches[0].signal, "out");
  EXPECT_EQ(kiCachedWitness->outputMismatches[0].signal, "out");
  EXPECT_EQ(cachedWitness->outputMismatches[0].signal,
            uncachedWitness->outputMismatches[0].signal);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PublicBaseCaseFrontierDoesNotRequireEarlierSafeFrames) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  problem.initialCondition = BoolExpr::Var(state);
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{state, BoolExpr::createTrue()}};
  problem.observedOutputNames = {"out"};
  problem.observedOutputExprs0 = {BoolExpr::Var(state)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  // Frontier BMC asks whether bad is reachable at this exact frame.  Requiring
  // earlier frames to be safe would incorrectly reject this valid frame-1
  // counterexample and would also widen dual-rail residual sweeps.
  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
  ASSERT_EQ(witness->outputMismatches.size(), 1u);
  EXPECT_EQ(witness->outputMismatches[0].signal, "out");
}

TEST_F(SequentialEquivalenceStrategyTests,
       LocalBaseCaseCacheProvesSafeMultiOutputFrontier) {
  KInductionProblem problem;
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"stable", "tracked"};
  problem.usesDualRailStateEncoding = true;
  problem.inputSymbols = {2};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.observedOutputExprs0 = {BoolExpr::createFalse(), BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse(), BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::Var(2)}};
  problem.transitions1 = {{4, BoolExpr::Var(2)}};
  problem.property = BoolExpr::And(
      makeEqualityExpr(
          problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]),
      makeEqualityExpr(
          problem.observedOutputExprs0[1], problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const auto cache = makeImcBaseCounterexampleCache(problem);
  const auto kiCache = makeKInductionBaseCounterexampleCache(problem);

  // Multi-output residual batches should prove the whole newest frontier safe
  // before splitting into per-output witness localization. This is the exact
  // fast path dual-rail KI residual runs need, and it must still agree with the
  // public base validator.
  EXPECT_FALSE(findImcBaseCounterexampleAtFrontier(
      *cache, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
  EXPECT_FALSE(findKInductionBaseCounterexampleAtFrontier(
      *kiCache, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
  EXPECT_FALSE(findBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0));
  EXPECT_FALSE(findBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
}

namespace {

std::unique_ptr<KInductionProblem> makeLargeDualRailPublicBaseProblem() {
  auto problem = std::make_unique<KInductionProblem>();
  problem->usesDualRailStateEncoding = true;
  problem->observedOutputNames = {"out0", "out1"};
  problem->state0Symbols = {2};
  problem->state1Symbols = {3};
  problem->allSymbols = {2, 3};
  problem->observedOutputExprs0 = {BoolExpr::Var(2), BoolExpr::Var(2)};
  problem->observedOutputExprs1 = {BoolExpr::Var(3), BoolExpr::Var(3)};
  problem->transitions0 = {{2, BoolExpr::Var(2)}};
  problem->transitions1 = {{3, BoolExpr::Var(3)}};
  for (size_t index = 0; index < 300; ++index) {
    problem->dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + index * 2, 1001 + index * 2});
  }
  problem->property = BoolExpr::And(
      makeEqualityExpr(
          problem->observedOutputExprs0[0], problem->observedOutputExprs1[0]),
      makeEqualityExpr(
          problem->observedOutputExprs0[1], problem->observedOutputExprs1[1]));
  problem->bad = BoolExpr::Not(problem->property);
  return problem;
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailPublicBaseCacheCoversDefaultHorizon) {
  auto problem = makeLargeDualRailPublicBaseProblem();

  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  EXPECT_FALSE(findBaseCounterexampleAtFrontier(
      *problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0));
  EXPECT_FALSE(findBaseCounterexampleAtFrontier(
      *problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 31));
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Large dual-rail residual sweeps should prove the normal default SEC
  // horizon once, then answer later safe frontiers from the exact prefix cache
  // instead of rebuilding the same AES-sized public base proof at 8,17,26,35.
  EXPECT_NE(
      stderrOutput.find("k-induction base coi k=32"),
      std::string::npos);
  EXPECT_EQ(
      detail::countTextOccurrences(stderrOutput, "k-induction base coi k=32"),
      1u);
  EXPECT_EQ(
      stderrOutput.find("k-induction base coi k=8"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailPublicBaseCacheStopsAtSweepMaxK) {
  // The prefix cache is keyed by problem address; a fresh generation keeps the
  // previous test's safe prefix from being reused for this problem.
  const KEPLER_FORMAL::Config::ScopedVerificationContext verificationContext;
  auto problem = makeLargeDualRailPublicBaseProblem();
  constexpr size_t maxK = 8;

  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  for (size_t depth = 0; depth <= maxK; ++depth) {
    EXPECT_FALSE(findBaseCounterexampleAtFrontier(
        *problem, KEPLER_FORMAL::Config::SolverType::KISSAT, depth, maxK));
  }
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // A sweep bounded by max_k must prove the public base prefix only up to that
  // depth, once, and answer the remaining frontiers from the cache.
  EXPECT_EQ(
      detail::countTextOccurrences(stderrOutput, "k-induction base coi k=8"),
      1u);
  EXPECT_EQ(
      stderrOutput.find("k-induction base coi k=32"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LocalBaseCaseCacheChecksExactFrontierWithoutSafePrefixAssumption) {
  KInductionProblem problem;
  constexpr size_t stickyBadState = 2;
  problem.state0Symbols = {stickyBadState};
  problem.allSymbols = {stickyBadState};
  problem.initialCondition = BoolExpr::Var(stickyBadState);
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{stickyBadState, BoolExpr::createTrue()}};
  problem.bad = BoolExpr::Var(stickyBadState);
  problem.property = BoolExpr::Not(problem.bad);

  const auto cache = makeImcBaseCounterexampleCache(problem);
  const auto witness = findImcBaseCounterexampleAtFrontier(
      *cache, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  // Newest-frontier validation must not assume earlier frames are safe.  A bad
  // state at frame 1 is still a real counterexample even when frame 0 was also
  // bad; the caller's monotonic sweep decides which witness to report first.
  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverUsesFallbackWitnessNamesForUnnamedSignals) {
  KInductionProblem problem;
  constexpr size_t input = 2;
  problem.inputSymbols = {input};
  problem.allSymbols = {input};
  problem.observedOutputExprs0 = {BoolExpr::createFalse()};
  problem.observedOutputExprs1 = {BoolExpr::Var(input)};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0);

  ASSERT_TRUE(witness.has_value());
  ASSERT_EQ(witness->inputTrace.size(), 1u);
  ASSERT_EQ(witness->inputTrace[0].assignments.size(), 1u);
  EXPECT_EQ(witness->inputTrace[0].assignments[0].signal, "input_2");
  ASSERT_EQ(witness->outputMismatches.size(), 1u);
  EXPECT_EQ(witness->outputMismatches[0].signal, "output_0");
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverPdrProofOnlyRejectsReachableFrontierBad) {
  KInductionProblem problem;
  constexpr size_t badState = 2;
  problem.state0Symbols = {badState};
  problem.allSymbols = {badState};
  problem.initialStateAssignments = {{badState, true}};
  problem.initializedStateCount = 1;
  problem.initialCondition = BoolExpr::Var(badState);
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionBad = problem.bad;
  problem.inductionProperty = problem.property;
  problem.totalStateCount = problem.state0Symbols.size();

  // PDR callers use this helper as a proof certificate. A reachable bad
  // frontier is SAT and must never be collapsed into "no witness means UNSAT".
  EXPECT_FALSE(provesNoBaseCounterexampleAtFrontier(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0));
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverObservationOnlyStartsSearchingAtFrameOne) {
  KInductionProblem problem;
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.observedOutputExprs0 = {BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::Var(2)}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
  ASSERT_EQ(witness->inputTrace.size(), 2u);
  EXPECT_EQ(witness->inputTrace.front().frame, 0u);
  EXPECT_EQ(witness->inputTrace.back().frame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverOffsetsWitnessAfterResetBootstrap) {
  KInductionProblem problem;
  problem.environmentInputNames = {"rst", "in"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2, 5};
  problem.resetBootstrapCycles = 2;
  problem.resetBootstrapInputs = {{2, true}};
  problem.bootstrapStateAssignments = {{3, false}, {4, false}};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4, 5};
  problem.observedOutputExprs0 = {BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::Var(5)}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
  ASSERT_EQ(witness->inputTrace.size(), 2u);
  EXPECT_EQ(witness->inputTrace[0].frame, 0u);
  ASSERT_EQ(witness->inputTrace[0].assignments.size(), 2u);
  EXPECT_EQ(witness->inputTrace[0].assignments[0].signal, "rst");
  EXPECT_FALSE(witness->inputTrace[0].assignments[0].value);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverIncompleteResetBootstrapUsesObservationFrontier) {
  KInductionProblem problem;
  problem.environmentInputNames = {"rst"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{2, true}};
  problem.bootstrapStateAssignments = {{3, false}};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.totalStateCount = 2;
  problem.observedOutputExprs0 = {BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::createFalse()}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  // The reset summary leaves state1 arbitrary, so frame 0 is the top-level
  // observation frontier.  A mismatching internal value there is not a concrete
  // SEC counterexample unless it survives into a later visible cycle.
  EXPECT_FALSE(findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0).has_value());
  EXPECT_FALSE(findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1).has_value());

  KInductionProblem completeMismatch = problem;
  completeMismatch.bootstrapStateAssignments = {{3, false}, {4, true}};
  completeMismatch.transitions1 = {{4, BoolExpr::createTrue()}};
  const auto completeWitness = findBaseCounterexample(
      completeMismatch, KEPLER_FORMAL::Config::SolverType::KISSAT, 0);
  ASSERT_TRUE(completeWitness.has_value());
  EXPECT_EQ(completeWitness->badFrame, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResetBootstrapDoesNotUseBinaryObservationFrontier) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{2, true}};
  problem.bootstrapStateAssignments = {{3, true}, {4, true}};
  problem.state0Symbols = {3, 4};
  problem.state1Symbols = {5, 6};
  problem.totalStateCount = 4;
  problem.property = BoolExpr::Var(7);

  // Dual rail represents resetless startup values as unknown rails.  Reusing
  // the binary observation frontier would make PDR validate an over-approximate
  // startup mismatch instead of proving the selected dual-rail property.
  EXPECT_FALSE(problem.usesResetBootstrapObservationFrontier());

  KInductionProblem binaryProblem = problem;
  binaryProblem.usesDualRailStateEncoding = false;
  EXPECT_TRUE(binaryProblem.usesResetBootstrapObservationFrontier());
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverExactDualRailBootstrapDerivesConcreteRailValue) {
  KInductionProblem problem;
  constexpr size_t mayBeOne = 2;
  constexpr size_t mayBeZero = 3;
  constexpr size_t reset = 4;
  problem.usesDualRailStateEncoding = true;
  problem.inputSymbols = {reset};
  problem.state0Symbols = {mayBeOne, mayBeZero};
  problem.allSymbols = {mayBeOne, mayBeZero, reset};
  problem.totalStateCount = 2;
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.initialStateAssignments = {
      {mayBeOne, true}, {mayBeZero, true}};
  problem.initializedStateCount = 2;
  problem.bootstrapStateAssignments = {{mayBeOne, false}, {mayBeZero, true}};
  problem.dualRailStatePairs = {DualRailSymbolPair{mayBeOne, mayBeZero}};
  problem.transitions0 = {
      {mayBeOne, BoolExpr::createFalse()},
      {mayBeZero, BoolExpr::createTrue()}};
  problem.property = BoolExpr::Not(
      BoolExpr::And(BoolExpr::Var(mayBeOne), BoolExpr::Var(mayBeZero)));
  problem.bad = BoolExpr::Not(problem.property);

  EXPECT_FALSE(findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0).has_value());

  KInductionProblem initialProblem = problem;
  initialProblem.inputSymbols.clear();
  initialProblem.allSymbols = {mayBeOne, mayBeZero};
  initialProblem.resetBootstrapCycles = 0;
  initialProblem.resetBootstrapInputs.clear();
  initialProblem.bootstrapStateAssignments.clear();
  initialProblem.initialStateAssignments = {
      {mayBeOne, false}, {mayBeZero, true}};
  initialProblem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(mayBeOne)), BoolExpr::Var(mayBeZero));
  initialProblem.initializedStateCount = 2;

  EXPECT_FALSE(findBaseCounterexample(
      initialProblem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0).has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialSteadyFrontierMismatchRequiresEngineValidation) {
  KInductionProblem combinationalProblem;
  EXPECT_TRUE(
      combinationalProblem.canReportSteadyFrontierMismatchAsCounterexample());

  KInductionProblem sequentialProblem;
  sequentialProblem.state0Symbols = {2};

  // A SAT steady-frontier result on sequential SEC can come from an arbitrary
  // reset-bootstrap startup assignment, so it is not a concrete counterexample
  // until the selected engine validates reachability.
  sequentialProblem.resetBootstrapCycles = 1;
  sequentialProblem.resetBootstrapInputs = {{3, true}};
  EXPECT_FALSE(
      sequentialProblem.canReportSteadyFrontierMismatchAsCounterexample());

  KInductionProblem completeBootstrapProblem = sequentialProblem;
  completeBootstrapProblem.bootstrapStateAssignments = {{2, true}};
  EXPECT_FALSE(
      completeBootstrapProblem.canReportSteadyFrontierMismatchAsCounterexample());

  KInductionProblem resetlessSequentialProblem;
  resetlessSequentialProblem.state0Symbols = {2};
  EXPECT_TRUE(
      resetlessSequentialProblem.canReportSteadyFrontierMismatchAsCounterexample());
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverHandlesActiveLowResetBootstrapInputs) {
  KInductionProblem problem;
  problem.environmentInputNames = {"rst_n", "in"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2, 5};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{2, false}};
  problem.bootstrapStateAssignments = {{3, false}, {4, false}};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4, 5};
  problem.observedOutputExprs0 = {BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::Var(5)}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 2);

  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
  ASSERT_EQ(witness->inputTrace.size(), 2u);
  // The reported witness trace is offset past the hidden bootstrap frame,
  // so an active-low reset is already deasserted in the visible input trace.
  EXPECT_TRUE(witness->inputTrace[0].assignments[0].value);
  EXPECT_TRUE(witness->inputTrace[1].assignments[0].value);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverPartialInitWithoutStateRelationUsesObservationFallback) {
  KInductionProblem problem;
  problem.environmentInputNames = {"in"};
  problem.observedOutputNames = {"out"};
  problem.inputSymbols = {2};
  problem.state0Symbols = {3};
  problem.state1Symbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.observedOutputExprs0 = {BoolExpr::Var(3)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{3, BoolExpr::Var(2)}};
  problem.transitions1 = {{4, BoolExpr::createFalse()}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(3));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 2;
  problem.property = makeEqualityExpr(
      problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);

  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ExactInterpolantSynthesizerDerivesOneStepReachableStateInvariant) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2, 3};
  problem.inputSymbols = {3};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  ExactInterpolantSynthesizer engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto interpolant = engine.deriveOneStepReachableStateInvariant(4);

  ASSERT_TRUE(interpolant.has_value());
  EXPECT_TRUE((*interpolant)->evaluate({{2, false}}));
  EXPECT_FALSE((*interpolant)->evaluate({{2, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       ExactInterpolantSynthesizerReturnsNulloptWhenStateBudgetIsExceeded) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.transitions0.emplace_back(2, BoolExpr::Var(2));
  problem.transitions0.emplace_back(3, BoolExpr::Var(3));
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  ExactInterpolantSynthesizer engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto interpolant = engine.deriveOneStepReachableStateInvariant(1);

  EXPECT_FALSE(interpolant.has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       ExactInterpolantSynthesizerReturnsNulloptWhenBadIsReachableInOneStep) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  ExactInterpolantSynthesizer engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto interpolant = engine.deriveOneStepReachableStateInvariant(4);

  EXPECT_FALSE(interpolant.has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       ExactInterpolantSynthesizerRejectsNonInductiveInterpolant) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.transitions0.emplace_back(2, BoolExpr::Var(3));
  problem.transitions0.emplace_back(3, BoolExpr::createTrue());
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  ExactInterpolantSynthesizer engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto interpolant = engine.deriveOneStepReachableStateInvariant(4);

  EXPECT_FALSE(interpolant.has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       ExactInterpolantSynthesizerUsesBootstrapAssignmentsAndComplementedStatePairs) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {{2, false}, {3, true}};
  problem.complementedStatePairs0 = {{2, 3}};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.transitions0.emplace_back(3, BoolExpr::createTrue());
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  ExactInterpolantSynthesizer engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto interpolant = engine.deriveOneStepReachableStateInvariant(4);

  ASSERT_TRUE(interpolant.has_value());
  EXPECT_TRUE((*interpolant)->evaluate({{2, false}, {3, true}}));
  EXPECT_FALSE((*interpolant)->evaluate({{2, true}, {3, false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineProvesEquivalentSmallTransitionSystem) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_LE(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFullyGeneralizesCheapConstantBlockedWideCubes) {
  KInductionProblem problem;
  // Keep this above PDR's per-group reserve-hint threshold. Missing a reserve
  // hint must not turn an otherwise exact, cheap proof into inconclusive.
  constexpr size_t kStateCount = 513;
  const size_t firstStateSymbol = 2;
  const size_t constantFalseSymbol = firstStateSymbol + kStateCount - 1;

  BoolExpr* bad = BoolExpr::createTrue();
  BoolExpr* init = BoolExpr::createTrue();
  problem.state0Symbols.reserve(kStateCount);
  problem.allSymbols.reserve(kStateCount);
  for (size_t index = 0; index < kStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    // Only the last target bit is impossible. The other bits share the opposite
    // SAT-root polarity, so this also checks that the failed-assumption core is
    // mapped back to the exact target literal rather than its first alias.
    problem.transitions0.emplace_back(
        symbol,
        symbol == constantFalseSymbol ? BoolExpr::createFalse()
                                      : BoolExpr::createTrue());
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kStateCount;
  problem.totalStateCount = kStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar secPdrTrace("KEPLER_SEC_PDR_TRACE", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("(!x" + std::to_string(constantFalseSymbol) + ")\n"),
      std::string::npos)
      << stderrOutput;

  // A broad scheduling probe may decline the same exact query before walking
  // more than 512 target transitions. UNKNOWN causes the caller to split; a
  // singleton/full run above still performs the exact proof.
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  KInductionProblem probeProblem = problem;
  probeProblem.usesDualRailStateEncoding = true;
  testing::internal::CaptureStderr();
  PDREngine probeEngine(
      probeProblem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto probeResult = probeEngine.run(
      2, probeProblem.property,
      PDRQueryLimits{/*predecessorConflictLimit=*/10000,
                     /*predecessorDecisionLimit=*/150000,
                     /*blockingConflictLimit=*/10000,
                     /*blockingDecisionLimit=*/150000,
                     /*predecessorEncodingNodeLimit=*/5 * 1000 * 1000,
                     /*predecessorNodeHintTargetLimit=*/512});
  const std::string probeStderr = testing::internal::GetCapturedStderr();

  EXPECT_EQ(probeResult.status, PDRStatus::Inconclusive) << probeStderr;
  EXPECT_NE(
      probeStderr.find(
          "predecessor encoding budget exhausted targets=513 nodes=0 "
          "node_limit=5000000 node_hint_target_limit=512"),
      std::string::npos)
      << probeStderr;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesIncrementalCoreForExactWideBlockedCube) {
  KInductionProblem problem;
  constexpr size_t kStateCount = 96;
  constexpr size_t firstStateSymbol = 2;

  BoolExpr* init = BoolExpr::createTrue();
  BoolExpr* bad = BoolExpr::createTrue();
  problem.state0Symbols.reserve(kStateCount);
  problem.allSymbols.reserve(kStateCount);
  for (size_t index = 0; index < kStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    problem.initialStateAssignments.push_back({symbol, false});
    // Keep the cheap 8-literal seed reachable, but make the full wide cube
    // unreachable through the remaining identity-held reset-low bits.
    problem.transitions0.emplace_back(
        symbol,
        index < 8 ? BoolExpr::createTrue() : BoolExpr::Var(symbol));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kStateCount;
  problem.totalStateCount = kStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  // Section V returns the failed target assumptions from the same incremental
  // solveRelative query. Figure 7 should start from that core without a second
  // SAT query or a separate validation solver.
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "generalized blocked cube level=1 size=96->1 checks=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineKeepsFailedAssumptionCoreOutsideExactInit) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.transitions0.emplace_back(3, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(2)),
      BoolExpr::Not(BoolExpr::Var(3)));
  problem.initialStateAssignments = {{2, false}, {3, false}};
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.bad = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Var(3));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  // The failed core is !x2, which overlaps Init. The authors' reduction keeps
  // an original target literal until the learned blocker is Init-disjoint.
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "predecessor core kept outside init core=1->2 target=2"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesIncrementalCoreForWideCubeWithMediumSupport) {
  KInductionProblem problem;
  constexpr size_t kStateCount = 96;
  constexpr size_t kHeldStateCount = 16;
  constexpr size_t firstStateSymbol = 2;

  BoolExpr* init = BoolExpr::createTrue();
  BoolExpr* bad = BoolExpr::createTrue();
  problem.state0Symbols.reserve(kStateCount);
  problem.allSymbols.reserve(kStateCount);
  for (size_t index = 0; index < kStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    problem.initialStateAssignments.push_back({symbol, false});
    const bool heldResetLow =
        index >= 8 && index < 8 + kHeldStateCount;
    problem.transitions0.emplace_back(
        symbol, heldResetLow ? BoolExpr::Var(symbol) : BoolExpr::createTrue());
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kStateCount;
  problem.totalStateCount = kStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  // Failed assumptions must be used directly regardless of transition-cone
  // width; there is no support threshold in the paper's solveRelative flow.
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "generalized blocked cube level=1 size=96->1 checks=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesIncrementalCoreForMediumCubeWithWideSupport) {
  KInductionProblem problem;
  constexpr size_t kTargetStateCount = 12;
  constexpr size_t kSupportStateCount = 40;
  constexpr size_t firstStateSymbol = 2;
  constexpr size_t firstSupportSymbol = firstStateSymbol + kTargetStateCount;

  BoolExpr* init = BoolExpr::createTrue();
  BoolExpr* bad = BoolExpr::createTrue();
  BoolExpr* wideSupport = BoolExpr::createTrue();
  problem.state0Symbols.reserve(kTargetStateCount + kSupportStateCount);
  problem.allSymbols.reserve(kTargetStateCount + kSupportStateCount);
  for (size_t index = 0; index < kSupportStateCount; ++index) {
    const size_t symbol = firstSupportSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
    wideSupport = BoolExpr::And(wideSupport, BoolExpr::Var(symbol));
  }
  for (size_t index = 0; index < kTargetStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    problem.initialStateAssignments.push_back({symbol, false});
    // The first four target bits remain reachable. The remaining target bits
    // depend on a broad support cone that is false in the startup frontier,
    // matching the measured AES 12-literal, 113-support level-zero blockers.
    problem.transitions0.emplace_back(
        symbol,
        index < 4
            ? BoolExpr::createTrue()
            : BoolExpr::And(BoolExpr::Var(symbol), wideSupport));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kTargetStateCount + kSupportStateCount;
  problem.totalStateCount = kTargetStateCount + kSupportStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "generalized blocked cube level=1 size=12->1 checks=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesIncrementalCoreForDualRailBlockedCube) {
  KInductionProblem problem;
  constexpr size_t kTargetStateCount = 12;
  constexpr size_t kSupportStateCount = 40;
  constexpr size_t firstStateSymbol = 2;
  constexpr size_t firstSupportSymbol = firstStateSymbol + kTargetStateCount;

  BoolExpr* init = BoolExpr::createTrue();
  BoolExpr* bad = BoolExpr::createTrue();
  BoolExpr* wideSupport = BoolExpr::createTrue();
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols.reserve(kTargetStateCount + kSupportStateCount);
  problem.allSymbols.reserve(kTargetStateCount + kSupportStateCount);
  for (size_t index = 0; index < kSupportStateCount; ++index) {
    const size_t symbol = firstSupportSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
    wideSupport = BoolExpr::And(wideSupport, BoolExpr::Var(symbol));
  }
  for (size_t index = 0; index < kTargetStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(
        symbol,
        index < 4
            ? BoolExpr::createTrue()
            : BoolExpr::And(BoolExpr::Var(symbol), wideSupport));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kTargetStateCount + kSupportStateCount;
  problem.totalStateCount = kTargetStateCount + kSupportStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "generalized blocked cube level=1 size=12->1 checks=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesIncrementalCoreForBroadDualRailBlockedCube) {
  KInductionProblem problem;
  constexpr size_t kTargetStateCount = 12;
  constexpr size_t kSupportStateCount = 160;
  constexpr size_t firstStateSymbol = 2;
  constexpr size_t firstSupportSymbol = firstStateSymbol + kTargetStateCount;

  BoolExpr* init = BoolExpr::createTrue();
  BoolExpr* bad = BoolExpr::createTrue();
  BoolExpr* wideSupport = BoolExpr::createTrue();
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols.reserve(kTargetStateCount + kSupportStateCount);
  problem.allSymbols.reserve(kTargetStateCount + kSupportStateCount);
  for (size_t index = 0; index < kSupportStateCount; ++index) {
    const size_t symbol = firstSupportSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
    wideSupport = BoolExpr::And(wideSupport, BoolExpr::Var(symbol));
  }
  for (size_t index = 0; index < kTargetStateCount; ++index) {
    const size_t symbol = firstStateSymbol + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
    bad = BoolExpr::And(bad, BoolExpr::Var(symbol));
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(
        symbol,
        index < 4
            ? BoolExpr::createTrue()
            : BoolExpr::And(BoolExpr::Var(symbol), wideSupport));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = kTargetStateCount + kSupportStateCount;
  problem.totalStateCount = kTargetStateCount + kSupportStateCount;
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "generalized blocked cube level=1 size=12->1 checks=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineIndexedInitFactsPreserveWideExactFrameZero) {
  constexpr size_t kStateCount = 2048;
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols.reserve(kStateCount);
  problem.allSymbols.reserve(kStateCount);
  problem.initialStateAssignments.reserve(kStateCount);
  problem.transitions0.reserve(kStateCount);
  for (size_t index = 0; index < kStateCount; ++index) {
    const size_t symbol = index + 2;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.initialStateAssignments.emplace_back(symbol, false);
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
  }
  problem.initialCondition = BoolExpr::createTrue();
  problem.initializedStateCount = kStateCount;
  problem.totalStateCount = kStateCount;
  problem.bad = BoolExpr::Var(problem.state0Symbols.back());
  problem.property = BoolExpr::Not(problem.bad);

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // Exact F[0] fixes every bit low. The immutable assignment index changes
  // only lookup cost; the final bad bit must remain unreachable.
  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsReachableBadState) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsOneStepCounterexampleForDocumentedBooleanMiter) {
  const auto problem = buildDocumentedBooleanPdrCounterexampleProblem();

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationRemovesIrrelevantBadStateLiterals) {
  auto problem = buildDocumentedBooleanPdrCounterexampleProblem();
  problem.state0Symbols.push_back(5);
  problem.allSymbols.push_back(5);
  problem.initialCondition = BoolExpr::And(
      problem.initialCondition, BoolExpr::Not(BoolExpr::Var(5)));
  problem.transitions0.emplace_back(
      5, BoolExpr::Xor(BoolExpr::Var(5), BoolExpr::Var(4)));

  const ScopedEnvVar secPdrTrace("KEPLER_SEC_PDR_TRACE", "1");
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  ASSERT_EQ(result.status, PDRStatus::Different);
  const auto badCubePos = stderrOutput.find("SEC PDR trace: bad_cube@F1");
  ASSERT_NE(badCubePos, std::string::npos);
  const auto nextTracePos = stderrOutput.find("SEC PDR trace:", badCubePos + 1);
  const std::string badCubeTrace = stderrOutput.substr(
      badCubePos,
      nextTracePos == std::string::npos ? std::string::npos
                                        : nextTracePos - badCubePos);
  EXPECT_NE(badCubeTrace.find("x2="), std::string::npos);
  EXPECT_NE(badCubeTrace.find("x3="), std::string::npos);
  // Section III-B of the FMCAD'11 PDR paper probes each state bit with X.
  // x5 cannot affect the bad XOR, so it must not survive in the obligation.
  EXPECT_EQ(badCubeTrace.find("x5="), std::string::npos);
  // Section V's on-demand encoding also avoids materializing x5 before the
  // same ternary reduction; the exact bad predicate has two state inputs.
  EXPECT_NE(
      stderrOutput.find("state_symbols=2 model_cube=2"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationShrinksPredecessorCubes) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 5};
  problem.allSymbols = problem.state0Symbols;
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(2)),
      BoolExpr::And(BoolExpr::Var(3), BoolExpr::Not(BoolExpr::Var(5))));
  problem.initializedStateCount = 3;
  problem.totalStateCount = 3;
  problem.transitions0 = {
      {2, BoolExpr::Var(3)},
      {3, BoolExpr::Var(3)},
      {5, BoolExpr::Var(5)},
  };
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  ASSERT_EQ(result.status, PDRStatus::Different);
  // Only x3 controls x2'. The current values of x2 and x5 must be removed by
  // the paper's ternary predecessor simulation before the cube is queued.
  EXPECT_NE(stderrOutput.find("predecessor_cube=1"), std::string::npos)
      << stderrOutput;
  // Exact F[0] still contributes all three initialized state constraints, but
  // only x3 is requested as a predecessor model value.
  EXPECT_NE(
      stderrOutput.find("predecessor_symbols=1 solver_symbols=3"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationStopsPropagationAtStableParent) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4};
  problem.allSymbols = problem.state0Symbols;
  problem.initialStateAssignments = {
      {2, false}, {3, true}, {4, true}};
  problem.initializedStateCount = 3;
  problem.totalStateCount = 3;
  problem.transitions0 = {
      {2, BoolExpr::Or(BoolExpr::Var(3), BoolExpr::Var(4))},
      {3, BoolExpr::Var(3)},
      {4, BoolExpr::Var(4)}};
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  // Either true input controls the OR. Replacing the first input by X leaves
  // the exact ternary value stable, so incremental cache propagation stops at
  // that parent without changing the paper's literal-removal result.
  EXPECT_NE(
      stderrOutput.find("ternary incremental propagation changed_values="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("stable_parents="), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationKeepsRemovedLiteralsUnknown) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = problem.state0Symbols;
  problem.initialStateAssignments = {{2, false}, {3, false}};
  problem.initialCondition = BoolExpr::createTrue();
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.transitions0 = {
      {2, BoolExpr::createTrue()}, {3, BoolExpr::createTrue()}};
  problem.bad = BoolExpr::Or(BoolExpr::Var(2), BoolExpr::Var(3));
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  ASSERT_EQ(result.status, PDRStatus::Different);
  ASSERT_EQ(result.bound, 1u);
  // With x2=x3=1, either literal alone initially appears removable from OR.
  // The paper keeps the first removal at X while testing the second, leaving
  // one literal in the generalized bad cube instead of unsoundly removing both.
  EXPECT_NE(
      stderrOutput.find(
          "bad cube level=1 source=ternary_simulation state_symbols=2 "
          "model_cube=2 cube=1"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationPropagatesRestoredLiteralDependencies) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4};
  problem.allSymbols = problem.state0Symbols;
  problem.initialStateAssignments = {{2, true}, {3, false}, {4, false}};
  problem.initializedStateCount = 3;
  problem.totalStateCount = 3;
  problem.transitions0 = {
      {2, BoolExpr::Var(2)},
      {3, BoolExpr::Var(3)},
      {4,
       BoolExpr::And(
           BoolExpr::Var(2),
           BoolExpr::Or(BoolExpr::Var(2), BoolExpr::Var(3)))}};
  problem.bad = BoolExpr::Var(4);
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  ASSERT_EQ(result.status, PDRStatus::Different);
  ASSERT_EQ(result.bound, 1u);
  // Probing x2 with X fails, so x2 is restored before x3 is probed. With
  // x2=1, x3 is irrelevant and the exact paper reduction keeps only x2.
  // Reusing the failed probe's stale X value would incorrectly retain x3.
  EXPECT_NE(stderrOutput.find("predecessor_cube=1"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("ternary incremental propagation changed_values="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("ternary evaluation memo storage reused entries="),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTernarySimulationPreservesSharedTransitionRoots) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4};
  problem.allSymbols = problem.state0Symbols;
  problem.initialStateAssignments = {{2, false}, {3, false}, {4, true}};
  problem.initialCondition = BoolExpr::createTrue();
  problem.initializedStateCount = 3;
  problem.totalStateCount = 3;

  // Both target bits use the same transition DAG. The ternary reducer may
  // share evaluation work, but it must still retain the controlling x4 value.
  BoolExpr* sharedTransition = BoolExpr::Var(4);
  problem.transitions0 = {
      {2, sharedTransition}, {3, sharedTransition}, {4, BoolExpr::Var(4)}};
  problem.bad = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  auto exactCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine engine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0, exactCache);
  const auto result = engine.run(1);
  const auto repeatedResult = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  // Exact metadata and dense ternary memo allocations survive serial output
  // runs, but every reducer must still produce the same predecessor.
  EXPECT_EQ(repeatedResult.status, result.status);
  EXPECT_EQ(repeatedResult.bound, result.bound);
  EXPECT_NE(stderrOutput.find("predecessor_cube=1"), std::string::npos)
      << stderrOutput;
  // Each tentative X assignment propagates through computed ancestors while
  // unaffected values reuse the shared transition-DAG evaluation memo.
  EXPECT_NE(
      stderrOutput.find("ternary evaluation memo storage reused entries="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("ternary mapped support cache reused="),
      std::string::npos)
      << stderrOutput;
  // The support index must retain the one controlling symbol shared by both
  // roots; this avoids rescanning unrelated roots without changing reduction.
  EXPECT_NE(stderrOutput.find("root_index_symbols=1"), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineBlockingUsesPaperRelativeInductionQuery) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{2, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  ASSERT_EQ(result.status, PDRStatus::Equivalent);
  // Query Q2 in Figure 1 includes !s in the current frame.
  EXPECT_NE(stderrOutput.find("exclude_target=1"), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesBootstrapAssignmentsAndComplementedStatePairs) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {{2, false}, {3, true}};
  problem.complementedStatePairs0 = {{2, 3}};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.transitions0.emplace_back(3, BoolExpr::createTrue());
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailUsesSameFrameComplementRailEqualities) {
  KInductionProblem problem = makeDualRailComplementedOutputProblemForTest();

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineRelationComponentCachePreservesTransitiveClosure) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4};
  problem.allSymbols = problem.state0Symbols;
  problem.initialStateAssignments = {{2, false}, {3, false}, {4, false}};
  problem.initialCondition = BoolExpr::createTrue();
  problem.initializedStateCount = 3;
  problem.totalStateCount = 3;
  problem.transitions0 = {
      {2, BoolExpr::Var(2)},
      {3, BoolExpr::Var(3)},
      {4, BoolExpr::Var(4)},
  };
  problem.sameFrameStateEqualityPairs0 = {{2, 3}, {3, 4}};
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  // The target cone initially contains only x2. Its immutable equality
  // component must still close transitively through x3 to x4 before the
  // target surface is retained.
  EXPECT_NE(stderrOutput.find("predecessor target surface cached target=1"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("cached solver created level=0 symbols=3"),
            std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineIndexedRelationsPreserveEverySameDesignConstraint) {
  constexpr size_t complement0 = 2;
  constexpr size_t complement0N = 3;
  constexpr size_t equality0 = 4;
  constexpr size_t equality0Peer = 5;
  constexpr size_t railOne = 6;
  constexpr size_t railZero = 7;
  constexpr size_t complement1 = 8;
  constexpr size_t complement1N = 9;
  constexpr size_t equality1 = 10;
  constexpr size_t equality1Peer = 11;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {complement0,   complement0N, equality0,
                           equality0Peer, railOne,      railZero};
  problem.state1Symbols = {complement1, complement1N, equality1, equality1Peer};
  problem.allSymbols = problem.state0Symbols;
  problem.allSymbols.insert(problem.allSymbols.end(),
                            problem.state1Symbols.begin(),
                            problem.state1Symbols.end());
  problem.complementedStatePairs0 = {{complement0, complement0N}};
  problem.complementedStatePairs1 = {{complement1, complement1N}};
  problem.sameFrameStateEqualityPairs0 = {{equality0, equality0Peer}};
  problem.sameFrameStateEqualityPairs1 = {{equality1, equality1Peer}};
  problem.dualRailStatePairs = {{railOne, railZero}};
  for (size_t index = 0; index < 32; ++index) {
    const size_t base = 1000 + index * 16;
    problem.complementedStatePairs0.emplace_back(base, base + 1);
    problem.complementedStatePairs1.emplace_back(base + 2, base + 3);
    problem.sameFrameStateEqualityPairs0.emplace_back(base + 4, base + 5);
    problem.sameFrameStateEqualityPairs1.emplace_back(base + 6, base + 7);
    problem.dualRailStatePairs.push_back({base + 8, base + 9});
  }
  problem.totalStateCount = problem.allSymbols.size();

  for (const size_t symbol : problem.state0Symbols) {
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
  }
  for (const size_t symbol : problem.state1Symbols) {
    problem.transitions1.emplace_back(symbol, BoolExpr::Var(symbol));
  }

  // Every disjunct violates one relation kind. The unrelated pairs force the
  // sparse index path; if it drops a relevant pair, F[0] admits a false CEX.
  BoolExpr* bad =
      makeEqualityExpr(BoolExpr::Var(complement0), BoolExpr::Var(complement0N));
  bad = BoolExpr::Or(bad, makeEqualityExpr(BoolExpr::Var(complement1),
                                           BoolExpr::Var(complement1N)));
  bad = BoolExpr::Or(bad, BoolExpr::Xor(BoolExpr::Var(equality0),
                                        BoolExpr::Var(equality0Peer)));
  bad = BoolExpr::Or(bad, BoolExpr::Xor(BoolExpr::Var(equality1),
                                        BoolExpr::Var(equality1Peer)));
  bad = BoolExpr::Or(bad, BoolExpr::Not(BoolExpr::Or(BoolExpr::Var(railOne),
                                                     BoolExpr::Var(railZero))));
  problem.bad = bad;
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionBad = problem.bad;
  problem.inductionProperty = problem.property;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrDeterministicWorklistSortsHashSetSymbols) {
  std::unordered_set<size_t> symbols;
  std::vector<size_t> rawIteration;
  std::vector<size_t> expected;

  for (const size_t symbol : {
           2u, 3u, 5u, 7u, 11u, 17u, 31u, 64u, 127u, 257u, 1025u}) {
    symbols.insert(symbol);
    rawIteration.assign(symbols.begin(), symbols.end());
    expected = rawIteration;
    std::sort(expected.begin(), expected.end());
    if (rawIteration != expected) {
      break;
    }
  }
  ASSERT_NE(rawIteration, expected)
      << "test data must expose non-sorted unordered_set traversal";

  EXPECT_EQ(detail::makeDeterministicPdrWorklist(symbols), expected);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrProofObligationsUseLowestFrameThenLifoOrder) {
  // Figure 6 orders by the lowest frame and reports a small benefit from
  // stack-like behavior among obligations in the same frame.
  EXPECT_TRUE(detail::pdrProofObligationPriorityLess(
      /*lhsLevel=*/0, /*lhsSequence=*/1,
      /*rhsLevel=*/1, /*rhsSequence=*/100));
  EXPECT_TRUE(detail::pdrProofObligationPriorityLess(
      /*lhsLevel=*/2, /*lhsSequence=*/8,
      /*rhsLevel=*/2, /*rhsSequence=*/7));
  EXPECT_FALSE(detail::pdrProofObligationPriorityLess(
      /*lhsLevel=*/2, /*lhsSequence=*/7,
      /*rhsLevel=*/2, /*rhsSequence=*/8));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrMergeSortedSymbolVectorsKeepsStableSurfaceSortedUnique) {
  const std::vector<size_t> stableSurface = {2, 4, 8, 16};
  const std::vector<size_t> localSymbols = {3, 4, 16, 32};

  const std::vector<size_t> merged =
      detail::mergeSortedPdrSymbolVectors(stableSurface, localSymbols);

  // Incremental predecessor caching and bad-state queries use this instead of
  // rebuilding a large unordered_set on every query. The result must remain
  // the exact sorted union used by FrameVariableStore.
  const std::vector<size_t> expected = {2, 3, 4, 8, 16, 32};
  EXPECT_EQ(merged, expected);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrWidenSortedSymbolSurfaceOnlyAddsMissingSymbols) {
  std::vector<size_t> stableSurface = {2, 4, 8};

  EXPECT_FALSE(
      detail::widenSortedPdrSymbolSurface(stableSurface, {2, 8}));
  EXPECT_EQ(stableSurface, (std::vector<size_t>{2, 4, 8}));

  // Section V's incremental predecessor solver uses this to stay alive when
  // neighboring target cubes add support symbols. The widened surface must
  // stay sorted and unique because it becomes the SAT variable list.
  EXPECT_TRUE(
      detail::widenSortedPdrSymbolSurface(stableSurface, {3, 4, 9}));
  EXPECT_EQ(stableSurface, (std::vector<size_t>{2, 3, 4, 8, 9}));

  EXPECT_FALSE(
      detail::widenSortedPdrSymbolSurface(stableSurface, {2, 3, 9}));
  EXPECT_EQ(stableSurface, (std::vector<size_t>{2, 3, 4, 8, 9}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrFrameSymbolSurfaceCacheRetainsInterleavedFrames) {
  detail::PdrFrameSymbolSurfaceCache cache;
  const int firstModel = 0;
  const int secondModel = 0;

  EXPECT_EQ(cache.widen(&firstModel, 1, {2, 6}),
            (std::vector<size_t>{2, 6}));
  EXPECT_EQ(cache.widen(&firstModel, 2, {3, 7}),
            (std::vector<size_t>{3, 7}));
  // Returning to F[1] must retain its earlier surface instead of replacing it
  // with the most recently visited frame's cache entry.
  EXPECT_EQ(cache.widen(&firstModel, 1, {4}),
            (std::vector<size_t>{2, 4, 6}));
  EXPECT_EQ(cache.widen(&firstModel, 2, {3}),
            (std::vector<size_t>{3, 7}));

  // Symbol identities are local to one transition model.
  EXPECT_EQ(cache.widen(&secondModel, 1, {5}),
            (std::vector<size_t>{5}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrWeightedLruCacheEvictsOnlyLeastRecentEntries) {
  detail::PdrWeightedLruCache<int, std::string, std::hash<int>> cache(5);

  EXPECT_EQ(cache.insert(1, "one", 2).evictedEntries, 0u);
  EXPECT_EQ(cache.insert(2, "two", 3).evictedEntries, 0u);
  ASSERT_NE(cache.find(1), nullptr);

  // Touching key 1 makes key 2 least recent. Inserting key 3 should preserve
  // that hot exact value instead of clearing the complete cache at its bound.
  const auto inserted = cache.insert(3, "three", 3);
  ASSERT_NE(inserted.value, nullptr);
  EXPECT_EQ(inserted.evictedEntries, 1u);
  EXPECT_EQ(*inserted.value, "three");
  EXPECT_NE(cache.find(1), nullptr);
  EXPECT_EQ(cache.find(2), nullptr);
  EXPECT_NE(cache.find(3), nullptr);
  EXPECT_EQ(cache.size(), 2u);
  EXPECT_EQ(cache.retainedWeight(), 5u);

  // An entry larger than the complete byte budget remains uncached and must
  // not evict exact entries that are still reusable.
  const auto oversized = cache.insert(4, "four", 6);
  EXPECT_EQ(oversized.value, nullptr);
  EXPECT_EQ(oversized.evictedEntries, 0u);
  EXPECT_EQ(cache.size(), 2u);
  EXPECT_EQ(cache.retainedWeight(), 5u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrStableUnsatCacheUsesItsOwnEntryBound) {
  constexpr size_t stableUnsatLimit = 8;

  // Exact-result LRU churn is intentionally absent from this policy: stable
  // UNSAT facts remain valid as IC3 strengthens a frame.
  EXPECT_FALSE(detail::shouldResetPdrStableUnsatCache(
      stableUnsatLimit - 1, stableUnsatLimit));
  EXPECT_TRUE(detail::shouldResetPdrStableUnsatCache(
      stableUnsatLimit, stableUnsatLimit));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrPredecessorUnsatCoreSharingUsesBaseContextOnly) {
  // A predecessor UNSAT core can be reused for stronger target cubes only when
  // it came from the monotonic base frame context. Q2 selector assumptions stay
  // target-local.
  EXPECT_TRUE(detail::shouldSharePredecessorUnsatCore(
      /*frameFingerprint=*/0,
      /*excludeTargetOnCurrentFrame=*/false));
  EXPECT_FALSE(detail::shouldSharePredecessorUnsatCore(
      /*frameFingerprint=*/7,
      /*excludeTargetOnCurrentFrame=*/false));
  EXPECT_FALSE(detail::shouldSharePredecessorUnsatCore(
      /*frameFingerprint=*/0,
      /*excludeTargetOnCurrentFrame=*/true));
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrDeterministicCubeOrderingSortsCandidates) {
  using CubeKey = std::vector<std::pair<size_t, bool>>;
  std::vector<CubeKey> cubes = {
      {{5, true}, {8, false}},
      {{3, true}},
      {{5, false}, {9, true}},
      {{5, false}, {8, true}},
      {{5, false}, {8, false}},
  };

  std::sort(
      cubes.begin(),
      cubes.end(),
      [](const CubeKey& lhs, const CubeKey& rhs) {
        return detail::pdrCubeAssignmentOrderLess(lhs, rhs);
      });

  const std::vector<CubeKey> expected = {
      {{3, true}},
      {{5, false}, {8, false}},
      {{5, false}, {8, true}},
      {{5, false}, {9, true}},
      {{5, true}, {8, false}},
  };
  EXPECT_EQ(cubes, expected);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDoesNotReuseNonInductiveStrengtheningAsFrameInvariant) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.transitions0.emplace_back(3, BoolExpr::Var(2));
  problem.bad = BoolExpr::Var(3);
  problem.property = BoolExpr::Not(problem.bad);
  // Init implies !x, but it is not inductive: x becomes true in the next step.
  // Reusing it as a frame fact would incorrectly hide the real bad state 11.
  problem.inductionProperty = BoolExpr::Not(BoolExpr::Var(2));
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineTriesSharedStrengtheningBeforeWeakStateSubsetFallback) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4, 5, 6, 7};
  problem.allSymbols = problem.state0Symbols;
  BoolExpr* init = BoolExpr::createTrue();
  for (const auto symbol : problem.state0Symbols) {
    init = BoolExpr::And(init, BoolExpr::Not(BoolExpr::Var(symbol)));
  }
  problem.initialCondition = BoolExpr::simplify(init);
  problem.initializedStateCount = problem.state0Symbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.transitions0.emplace_back(3, BoolExpr::createFalse());
  problem.transitions0.emplace_back(4, BoolExpr::createFalse());
  problem.transitions0.emplace_back(5, BoolExpr::createFalse());
  problem.transitions0.emplace_back(6, BoolExpr::createTrue());
  problem.transitions0.emplace_back(7, BoolExpr::createFalse());
  // PDR should prefer the validated shared strengthening below before falling
  // back to its regular frame-clause loop.
  problem.observedOutputExprs0 = {BoolExpr::Var(6)};
  problem.observedOutputExprs1 = {BoolExpr::Var(7)};
  problem.bad = BoolExpr::Var(5);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = BoolExpr::Not(BoolExpr::Var(4));
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("frame invariant shared_strengthening"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("PDR using validated SEC strengthening frame invariant"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesPropertyAsFallbackImmediateProof) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  // This strengthening is not implied by Init, so PDR must fall back to the
  // checked SEC property instead of dropping straight into the full clause loop.
  problem.inductionProperty = BoolExpr::Var(2);
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineProvesEquivalentWithinThreeFrames) {
  const auto problem = buildLinearChainSecProblem(4);

  // This is an engine-regression check for the current binary-chain model and
  // current clause-generalization behavior.  It is not a portable "classic PDR
  // must prove safe exactly at k=3" theorem: safe IC3/PDR proofs may converge
  // earlier whenever a stronger inductive invariant is learned.
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_LE(result.bound, 3u);
  // Figure 7 visits each original literal once. A four-literal cube must not
  // trigger a fifth Q2 probe by retrying an earlier SAT removal after the cube
  // changes, which is the stronger generalization rejected in Section VI-B.
  EXPECT_EQ(stderrOutput.find("size=4->2 checks=5"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("size=4->2 checks=4"), std::string::npos)
      << stderrOutput;
  // Section V's default solveRelative call returns only SAT/UNSAT. Figure 7
  // does not request EXTRACTMODEL, so generalization must not decode and
  // ternary-reduce a predecessor cube that its caller immediately discards.
  EXPECT_NE(
      stderrOutput.find(
          "result=sat cached_assumptions=1 model_extracted=0 "
          "purpose=generalize"),
      std::string::npos)
      << stderrOutput;
  // Once Figure 7 finishes, its temporary Q2 selectors no longer help
  // recursive blocking. Retire them so long exact runs do not accumulate
  // inactive generalization contexts in the shared SAT solver.
  EXPECT_NE(
      stderrOutput.find(
          "Q2 status selectors retired after generalization count="),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsDeepFailureAfterSelectorEviction) {
  // A five-bit shift register with feedback walks through all 31 non-zero
  // states from 00001 and reaches 10000 last, after 30 steps. Blocking its
  // states one by one fills the Q2 selector cache of the shared solver.
  KInductionProblem problem;
  problem.state0Symbols = {2, 3, 4, 5, 6};
  problem.allSymbols = problem.state0Symbols;
  problem.initialCondition = BoolExpr::Var(2);
  problem.bad = BoolExpr::Var(6);
  for (size_t symbol = 3; symbol <= 6; ++symbol) {
    problem.initialCondition = BoolExpr::And(
        problem.initialCondition, BoolExpr::Not(BoolExpr::Var(symbol)));
    problem.bad =
        BoolExpr::And(problem.bad, BoolExpr::Not(BoolExpr::Var(symbol - 1)));
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol - 1));
  }
  problem.transitions0.emplace_back(
      2, BoolExpr::Xor(BoolExpr::Var(6), BoolExpr::Var(3)));
  problem.initializedStateCount = problem.state0Symbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.property = BoolExpr::Not(problem.bad);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(40);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 30u);
  EXPECT_NE(
      stderrOutput.find("Q2 selector cache evicted"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailGeneralizationReusesSmallPersistentExactSolver) {
  const auto problem = buildSharedPdrNarrowProbeProblem();
  BoolExpr* narrowProperty = makeEqualityExpr(
      problem.observedOutputExprs0.front(),
      problem.observedOutputExprs1.front());
  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);
  const auto broadResult = engine.run(3, problem.property);
  const auto narrowResult = engine.run(3, narrowProperty);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(broadResult.status, PDRStatus::Different) << stderrOutput;
  EXPECT_EQ(narrowResult.status, PDRStatus::Equivalent) << stderrOutput;
  // Rebuilding a local exact solver costs more than reusing this small
  // level-local context, even though the current query has a narrower cone.
  EXPECT_EQ(
      stderrOutput.find("narrow_generalization_probe result="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "result=sat cached_assumptions=1 model_extracted=0 "
          "purpose=generalize"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailGeneralizationUsesNarrowExactSolverForWideContext) {
  const auto problem = buildSharedPdrNarrowProbeProblem(
      256,
      /*decoysReachable=*/false,
      /*conjunctiveDecoyBad=*/true);
  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);
  const auto result = engine.run(3, problem.property);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("narrow_generalization_probe result="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("persistent_request_symbols="),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineCumulativeCadicalBudgetExhaustionIsInconclusive) {
  constexpr size_t state = 2;
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  problem.totalStateCount = 1;
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(state));
  problem.initialStateAssignments = {{state, false}};
  problem.initializedStateCount = 1;
  problem.transitions0 = {{state, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(state);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(state)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"bounded_output"};

  SATSolverWrapper::CadicalWorkBudget exhaustedBudget(
      /*conflictLimit=*/0,
      /*decisionLimit=*/0,
      /*tickLimit=*/0);
  PDRResult boundedResult;
  {
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(exhaustedBudget);
    PDREngine boundedEngine(
        problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    boundedResult = boundedEngine.run(2);
  }

  PDREngine unboundedEngine(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto unboundedResult = unboundedEngine.run(2);

  EXPECT_EQ(boundedResult.status, PDRStatus::Inconclusive);
  EXPECT_TRUE(exhaustedBudget.exhausted());
  EXPECT_EQ(unboundedResult.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineNarrowGeneralizationUnknownFallsBackToPersistentSolver) {
  const auto problem = buildSharedPdrNarrowProbeProblem(
      256,
      /*decoysReachable=*/false,
      /*conjunctiveDecoyBad=*/true);
  BoolExpr* narrowProperty = makeEqualityExpr(
      problem.observedOutputExprs0.front(),
      problem.observedOutputExprs1.front());
  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);
  // Prime the shared exact-query caches before exercising the bounded wide
  // context and its narrow generalization fallback.
  const auto primeResult = engine.run(3, narrowProperty);
  const auto result = engine.run(
      3,
      problem.property,
      PDRQueryLimits{
          /*predecessorConflictLimit=*/0,
          /*predecessorDecisionLimit=*/1,
          /*blockingConflictLimit=*/250 * 1000,
          /*blockingDecisionLimit=*/10 * 1000 * 1000});
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(primeResult.status, PDRStatus::Equivalent) << stderrOutput;
  EXPECT_EQ(result.status, PDRStatus::Inconclusive) << stderrOutput;
  // UNKNOWN from the bounded narrow attempt is not interpreted as blocked.
  // The same exact Q2 query must continue through the established solver path.
  EXPECT_NE(
      stderrOutput.find(
          "narrow_generalization_probe result=unknown fallback=persistent"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "predecessor query budget exhausted limit=0 decision_limit=1"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDoesNotSubstituteRetainedModelForExactPredecessorSolve) {
  const auto problem = buildLinearChainSecProblem(4);
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");

  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  // Reusing the prepared CNF and assumptions is safe. Reusing the previous SAT
  // assignment as the answer changes finite-budget witness selection and once
  // collapsed strict dual-rail SEC coverage from 539/598 outputs to 0/598.
  EXPECT_NE(
      stderrOutput.find("predecessor target assumptions reused"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("predecessor cached SAT model reused"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineLiftsBlockedCubeThroughRelativeInductiveFrames) {
  const auto problem = buildLinearChainSecProblem(6);
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");

  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(5);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  // Figure 6 repeatedly calls solveRelative(next(z)); this fixture has a
  // blocker first learned in F2 that is also relatively inductive in F3.
  EXPECT_NE(
      stderrOutput.find("blocked cube lifted level=2->3"),
      std::string::npos)
      << stderrOutput;
  // Reusing a predecessor solver at a stable symbol surface should consume
  // only clauses appended since its previous query.
  EXPECT_NE(
      stderrOutput.find(
          "predecessor cached solver frame sync source=frame_log"),
      std::string::npos)
      << stderrOutput;
  // Repeated solveRelative calls for one obligation must reuse only the
  // prepared assumption surface; each call still performs its exact SAT solve.
  EXPECT_NE(
      stderrOutput.find("predecessor target assumptions reused"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineProvesClassicSafeChainsWithinDepthsThreeFourFive) {
  for (const size_t proofDepth : {size_t{3}, size_t{4}, size_t{5}}) {
    const auto problem =
        buildClassicPdrOneHotUnreachableBadChainProblem(proofDepth);

    // Do not tighten this to bound == proofDepth.  For safe properties, exact
    // convergence depth is not a classic PDR/IC3 semantic contract: clause
    // generalization is allowed to learn the whole unreachable suffix earlier.
    // Exact depth is meaningful for the reachable counterexample test below.
    PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto result = engine.run(proofDepth);

    EXPECT_EQ(result.status, PDRStatus::Equivalent)
        << "proofDepth=" << proofDepth;
    EXPECT_LE(result.bound, proofDepth) << "proofDepth=" << proofDepth;
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsClassicCounterexamplesAtDepthsThreeFourFive) {
  for (const size_t badDepth : {size_t{3}, size_t{4}, size_t{5}}) {
    const auto problem =
        buildClassicPdrOneHotReachableBadChainProblem(badDepth);

    PDREngine earlyEngine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto earlyResult = earlyEngine.run(badDepth - 1);

    // Figure 6 requeues next(s), specifically allowing a counterexample longer
    // than the current trace. A trace one frame short must still find this bug.
    EXPECT_EQ(earlyResult.status, PDRStatus::Different)
        << "badDepth=" << badDepth;
    EXPECT_EQ(earlyResult.bound, badDepth) << "badDepth=" << badDepth;

    PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto result = engine.run(badDepth);

    EXPECT_EQ(result.status, PDRStatus::Different)
        << "badDepth=" << badDepth;
    EXPECT_EQ(result.bound, badDepth) << "badDepth=" << badDepth;
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       PdrDebugFormattingPrintsDocumentedBooleanMiterProblemAndFrames) {
  const auto problem = buildDocumentedBooleanPdrCounterexampleProblem();

  const std::string formattedProblem = formatKInductionProblemForDebug(problem);
  EXPECT_NE(formattedProblem.find("description: documented Boolean PDR counterexample miter"),
            std::string::npos);
  EXPECT_NE(formattedProblem.find("state0_symbols: [x2]"), std::string::npos);
  EXPECT_NE(formattedProblem.find("state1_symbols: [x3]"), std::string::npos);
  EXPECT_NE(formattedProblem.find("input_symbols: [x4]"), std::string::npos);
  EXPECT_NE(formattedProblem.find("transition_formula:"), std::string::npos);
  EXPECT_NE(formattedProblem.find("x2' = ~x2"), std::string::npos);
  EXPECT_TRUE(
      formattedProblem.find("x3' = x3 AND x4") != std::string::npos ||
      formattedProblem.find("x3' = x4 AND x3") != std::string::npos)
      << formattedProblem;
  EXPECT_NE(formattedProblem.find("bad: x2 XOR x3"), std::string::npos);

  const ScopedEnvVar secPdrTrace("KEPLER_SEC_PDR_TRACE", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_NE(stderrOutput.find("SEC PDR trace: problem"), std::string::npos);
  EXPECT_NE(stderrOutput.find("transition_formula:"), std::string::npos);
  EXPECT_NE(stderrOutput.find("SEC PDR trace: seeded_frames"), std::string::npos);
  EXPECT_NE(stderrOutput.find("F[1]"), std::string::npos);
  EXPECT_NE(stderrOutput.find("SEC PDR trace: bad_cube@F1"), std::string::npos);
  EXPECT_NE(stderrOutput.find("{x2=1, x3=0}"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ProofProblemDebugFormatsConstantsAndInvalidExpressions) {
  BoolExpr invalid;
  KInductionProblem problem;
  problem.description = "debug edge cases";
  problem.allSymbols = {0, 1, 2};
  problem.state0Symbols = {0, 1};
  problem.transitions0.emplace_back(0, &invalid);
  problem.property = BoolExpr::Not(BoolExpr::Var(0));
  problem.bad = BoolExpr::Var(1);

  const std::string formattedProblem = formatKInductionProblemForDebug(problem);

  EXPECT_NE(formattedProblem.find("state0_symbols: [FALSE, TRUE]"),
            std::string::npos);
  EXPECT_NE(formattedProblem.find("FALSE' = <invalid>"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ProofProblemDebugFormatsDeepExpressionsWithoutCallStackRecursion) {
  constexpr size_t kExpressionDepth = 60000;
  BoolExpr* property = BoolExpr::Var(2);
  for (size_t index = 0; index < kExpressionDepth; ++index) {
    property = BoolExpr::And(property, BoolExpr::Var(index + 3));
  }

  KInductionProblem problem;
  problem.description = "deep debug expression";
  problem.property = property;

  // Full PDR tracing formats production ASIC DAGs deeper than the native
  // thread stack. The formatter must traverse that exact DAG iteratively.
  const std::string formattedProblem = formatKInductionProblemForDebug(problem);

  EXPECT_NE(formattedProblem.find("property:"), std::string::npos);
  EXPECT_NE(formattedProblem.find("x2"), std::string::npos);
  EXPECT_NE(
      formattedProblem.find("x" + std::to_string(kExpressionDepth + 2)),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineProvesEquivalentSmallTransitionSystem) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_LE(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionDualRailUsesSameFrameComplementRailEqualities) {
  KInductionProblem problem = makeDualRailComplementedOutputProblemForTest();

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineBatchesWideOutputProofs) {
  KInductionProblem problem;
  for (size_t i = 0; i < 129; ++i) {
    const size_t symbol = 2 + i;
    problem.allSymbols.push_back(symbol);
    problem.observedOutputNames.push_back("out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(symbol));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(symbol));
  }

  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  size_t baseChecks = 0;
  size_t pos = 0;
  const std::string needle = "SEC diag: k-induction base k=0 begin";
  while ((pos = stderrOutput.find(needle, pos)) != std::string::npos) {
    ++baseChecks;
    pos += needle.size();
  }

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(baseChecks, 5u);
  EXPECT_NE(stderrOutput.find("SEC diag: k-induction problem outputs=129"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionBatchDecisionLimitSettingKeepsProofSound) {
  KInductionProblem problem =
      makeDualRailLocalFalseInvariantProblemForTest(/*outputCount=*/2);

  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  const ScopedEnvVar decisionLimit("KEPLER_SEC_KI_BATCH_DECISION_LIMIT", "0");
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // The batch decision limit is a performance guard for broad output slices.
  // Even an aggressively tiny limit must not change the proof result: the
  // engine can still split or prove smaller slices using only the encoded
  // transition relation.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionStepConstrainsResetInputsAfterBootstrap) {
  KInductionProblem problem;
  constexpr size_t state0 = 2;
  constexpr size_t state1 = 3;
  constexpr size_t reset = 4;
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.inputSymbols = {reset};
  problem.allSymbols = {state0, state1, reset};
  problem.transitions0 = {{state0, BoolExpr::Var(reset)}};
  problem.transitions1 = {{state1, BoolExpr::createFalse()}};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.property =
      makeEqualityExpr(BoolExpr::Var(state0), BoolExpr::Var(state1));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  // The induction query starts after the boot/reset prefix.  If reset is left
  // unconstrained here, the proof can invent a later reset assertion and break
  // a property that is valid in the post-bootstrap SEC environment.
  EXPECT_TRUE(provesByInduction(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailLeafResourceLimitContinuesToNextFrontier) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  // The leaf limit bounds decisions, not propagation.  This tiny invariant
  // proof closes without decisions, so it must still be accepted instead of
  // being treated as a resource-limited UNKNOWN.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailDeferredBaseLeafContinuesAfterResourceLimitedStep) {
  KInductionProblem problem;
  constexpr size_t stateA = 2;
  constexpr size_t stateB = 3;
  BoolExpr* const badState =
      BoolExpr::And(BoolExpr::Var(stateA), BoolExpr::Not(BoolExpr::Var(stateB)));
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {stateA, stateB};
  problem.allSymbols = {stateA, stateB};
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(stateA)),
                    BoolExpr::Not(BoolExpr::Var(stateB)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.transitions0 = {
      {stateA, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateB, BoolExpr::createFalse()}};
  for (size_t i = 0; i < 2; ++i) {
    problem.observedOutputNames.push_back("out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(badState);
    problem.observedOutputExprs1.push_back(BoolExpr::createFalse());
  }
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  // Output slices share one concrete base check at the end.  If a capped leaf
  // step is UNKNOWN at k=1, KI must still try the k=2 obligation instead of
  // reporting the output uncovered; the final shared base check remains the
  // gate that makes the sliced proof a real SEC proof.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(result.bound, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailDeferredBaseLeafContinuesAfterUnknownStep) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  constexpr size_t kXorStateSymbols = 4096;
  BoolExpr* xorCone = BoolExpr::Var(2);
  for (size_t symbol = 3; symbol < 2 + kXorStateSymbols; ++symbol) {
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    xorCone = BoolExpr::Xor(xorCone, BoolExpr::Var(symbol));
  }
  problem.state0Symbols.insert(problem.state0Symbols.begin(), 2);
  problem.allSymbols.insert(problem.allSymbols.begin(), 2);
  problem.observedOutputNames = {"out0", "out1"};
  problem.observedOutputExprs0 = {xorCone, xorCone};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "100");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "100");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(4);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // This intentionally hard residual has already lost the original output
  // count, as happens after SEC residual subsetting.  The rail-state surface
  // must still stop repeated resource-limited leaves, but only after allowing
  // later strict KI depths for outputs that first become inductive there.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(result.bound, 4u);
  EXPECT_NE(
      stderrOutput.find("resource-limited; deferred base continues"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find(
          "resource-limited deferred leaf limit reached; reporting inconclusive"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailDeferredBaseSmallLeafKeepsSearchingAfterUnknownStep) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  constexpr size_t kXorStateSymbols = 64;
  BoolExpr* xorCone = BoolExpr::Var(2);
  for (size_t symbol = 3; symbol < 2 + kXorStateSymbols; ++symbol) {
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    xorCone = BoolExpr::Xor(xorCone, BoolExpr::Var(symbol));
  }
  problem.state0Symbols.insert(problem.state0Symbols.begin(), 2);
  problem.allSymbols.insert(problem.allSymbols.begin(), 2);
  problem.observedOutputNames = {"out0", "out1"};
  problem.observedOutputExprs0 = {xorCone, xorCone};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "100");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "100");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Small residual surfaces are cheap enough to keep the full strict KI depth
  // search.  The wide-output early stop must not drop coverage for compact
  // designs that may close at a later k.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(result.bound, 3u);
  EXPECT_EQ(
      stderrOutput.find(
          "resource-limited deferred leaf limit reached; reporting inconclusive"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSmallLeafUsesNormalProofProfileByDefault) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.originalObservedOutputCount = 18;

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Compact designs such as GCD need an unbounded strict KI leaf by default;
  // otherwise every depth can become UNKNOWN before the useful induction
  // search.  They also keep the strict simple-path strengthening because the
  // rail-state surface is small enough for the loop-free clauses to pay off.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction simple path states="),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("profile_symbols=4096"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailInductionKeepsUnknownRailValuesInLegalStateDomain) {
  KInductionProblem problem;
  constexpr size_t mayBeOne = 2;
  constexpr size_t mayBeZero = 3;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {mayBeOne, mayBeZero};
  problem.allSymbols = {mayBeOne, mayBeZero};
  problem.totalStateCount = 2;
  problem.dualRailStatePairs = {DualRailSymbolPair{mayBeOne, mayBeZero}};
  problem.property = BoolExpr::Not(
      BoolExpr::And(BoolExpr::Var(mayBeOne), BoolExpr::Var(mayBeZero)));
  problem.bad = BoolExpr::Not(problem.property);

  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          1,
          std::nullopt),
      InductionProofStatus::NotProved);

  problem.bootstrapStateAssignments = {{mayBeOne, false}, {mayBeZero, true}};

  // Bootstrap assignments constrain only the reachable initial frontier.
  // Arbitrary induction frames still use the paper's legal ternary domain,
  // where 11 is X, so this property is not inductive.
  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          1,
          std::nullopt),
      InductionProofStatus::NotProved);

  problem.deferBaseCaseChecks = true;
  // Deferring a local base check changes neither that domain nor the result.
  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          1,
          std::nullopt),
      InductionProofStatus::NotProved);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSmallDeferredLeafUsesDirectProofProfileWithoutCdcl) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.deferBaseCaseChecks = true;
  problem.originalObservedOutputCount = 18;

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "100");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // A deferred small residual leaf may still use a decision cap when explicitly
  // requested.  Use the direct dual-rail proof profile, but reserve the
  // SAT-oriented direct-CDCL mix for genuinely large parent rail-state leaves.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("profile_symbols=4096"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("direct_cdcl=0"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailDeferredLeafUsesDirectProofProfileAfterSplitting) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.deferBaseCaseChecks = true;
  for (size_t index = 0; index < 300; ++index) {
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + index * 2, 1001 + index * 2});
  }

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "100");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Deferred leaves come from residual splitting; the large parent rail-state
  // surface should keep Kissat on the direct capped profile even when the
  // reduced strict-KI cone for this leaf is small.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("profile_symbols=4096"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("direct_cdcl=1"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DirectDualRailInductionAllowsKissatPropagationUnderLeafLimit) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");

  // The dual-rail leaf cap bounds decisions, but Kissat may still close tiny
  // UNSAT obligations by propagation before making any decision.
  EXPECT_TRUE(provesByInduction(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          1,
          std::nullopt),
      InductionProofStatus::Proved);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SupportBoundedOutputBatchingKeepsModerateOutputSlicesTogether) {
  KInductionProblem problem;
  for (size_t i = 0; i < 40; ++i) {
    const size_t symbol = 2 + i;
    problem.allSymbols.push_back(symbol);
    problem.observedOutputNames.push_back("out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(symbol));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(symbol));
  }

  // PDR uses this moderate output-batch shape to avoid hundreds of identical
  // one-output proof attempts while still bounding each SAT cone by output
  // count and support.
  const auto batches =
      buildSupportBoundedOutputBatches(problem, OutputBatchingLimits{16, 512});

  ASSERT_EQ(batches.size(), 3u);
  EXPECT_EQ(batches[0], (std::pair<size_t, size_t>(0, 16)));
  EXPECT_EQ(batches[1], (std::pair<size_t, size_t>(16, 32)));
  EXPECT_EQ(batches[2], (std::pair<size_t, size_t>(32, 40)));
}

TEST_F(SequentialEquivalenceStrategyTests,
       ConfigureOutputBatchPreservesImmutableSameDesignRelations) {
  KInductionProblem source;
  source.observedOutputNames = {"out0", "out1"};
  source.observedOutputExprs0 = {BoolExpr::Var(2), BoolExpr::Var(3)};
  source.observedOutputExprs1 = {BoolExpr::Var(4), BoolExpr::Var(5)};
  source.sameFrameStateEqualityPairs0 = {{10, 11}, {12, 13}};
  source.sameFrameStateEqualityPairs1 = {{20, 21}, {22, 23}};

  // A reusable batch starts as the source model. Selecting another output
  // range must replace only output-owned fields and retain model relations.
  KInductionProblem batch = source;
  configureOutputBatchProblem(batch, source, 0, 1);
  EXPECT_EQ(batch.sameFrameStateEqualityPairs0,
            source.sameFrameStateEqualityPairs0);
  EXPECT_EQ(batch.sameFrameStateEqualityPairs1,
            source.sameFrameStateEqualityPairs1);

  configureOutputBatchProblem(batch, source, 1, 2);
  EXPECT_EQ(batch.sameFrameStateEqualityPairs0,
            source.sameFrameStateEqualityPairs0);
  EXPECT_EQ(batch.sameFrameStateEqualityPairs1,
            source.sameFrameStateEqualityPairs1);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailOutputBatchingStartsWithModerateSharedConeSlices) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  for (size_t i = 0; i < 80; ++i) {
    problem.observedOutputNames.push_back("out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(10 + i));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(20 + i));
  }

  const auto batches = buildSupportBoundedOutputBatches(problem);

  ASSERT_EQ(batches.size(), 10u);
  // Dual-rail KI keeps small exact OR batches together, but avoids the old
  // 64-output starting slice that built a wide transition CNF before splitting.
  EXPECT_EQ(batches[0], (std::pair<size_t, size_t>(0, 8)));
  EXPECT_EQ(batches[9], (std::pair<size_t, size_t>(72, 80)));
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailHugeOutputBatchingStartsAtStrictLeaves) {
  KInductionProblem problem;
  constexpr size_t kSwervRailStatePairs = 45096;
  problem.usesDualRailStateEncoding = true;
  for (size_t i = 0; i < 16; ++i) {
    problem.observedOutputNames.push_back("huge_out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(10 + i));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(100 + i));
  }
  for (size_t i = 0; i < kSwervRailStatePairs; ++i) {
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + i * 2, 1001 + i * 2});
  }

  const auto batches = buildSupportBoundedOutputBatches(problem);

  // A Swerv/BP-sized rail surface should not first rebuild broad UNKNOWN
  // batches that immediately split.  Each returned slice is still a normal
  // one-output strict k-induction obligation.
  ASSERT_EQ(batches.size(), 16u);
  EXPECT_EQ(batches.front(), (std::pair<size_t, size_t>(0, 1)));
  EXPECT_EQ(batches.back(), (std::pair<size_t, size_t>(15, 16)));
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSmallOutputBatchingKeepsPublicConjunctionTogether) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  for (size_t i = 0; i < 18; ++i) {
    problem.observedOutputNames.push_back("out" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(10 + i));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(100 + i));
  }
  for (size_t i = 0; i < 70; ++i) {
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + i * 2, 1001 + i * 2});
  }

  const auto batches = buildSupportBoundedOutputBatches(problem);

  // GCD-sized dual-rail designs often close only when the public output
  // conjunction is the strict KI property.  Keep those compact surfaces as one
  // proof obligation instead of prematurely falling into residual leaves.
  ASSERT_EQ(batches.size(), 1u);
  EXPECT_EQ(batches[0], (std::pair<size_t, size_t>(0, 18)));
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualBatchingCarriesPublicHypothesisToSingleLeaf) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  residual.initialCondition = BoolExpr::simplify(initial);
  residual.initializedStateCount = kOutputs * 2;
  residual.totalStateCount = kOutputs * 2;
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);
  EXPECT_EQ(
      residual.lazyTransitions->dualRailResidualPublicOutputCount,
      kOutputs);
  EXPECT_EQ(
      residual.lazyTransitions->dualRailResidualPublicProperty,
      residual.property);

  KInductionProblem leaf = residual;
  configureOutputBatchProblem(leaf, residual, 0, 1);
  leaf.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Strategy residual batching may eventually call KI on one public output.  The
  // one-output leaf still proves a strict step from the remembered residual
  // public conjunction; no internal cross-design state equality is introduced.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("source_outputs=4"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailPublicHypothesisKeepsLeafBadPredicate) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  residual.state0Symbols = {10, 11};
  residual.state1Symbols = {20, 21};
  residual.allSymbols = {10, 11, 20, 21};
  residual.transitions0 = {
      {10, BoolExpr::Var(11)},
      {11, BoolExpr::createTrue()}};
  residual.transitions1 = {
      {20, BoolExpr::Var(21)},
      {21, BoolExpr::createFalse()}};
  residual.observedOutputNames = {"out0", "out1"};
  residual.observedOutputExprs0 = {BoolExpr::Var(10), BoolExpr::Var(11)};
  residual.observedOutputExprs1 = {BoolExpr::Var(20), BoolExpr::Var(21)};
  residual.property = BoolExpr::And(
      makeEqualityExpr(
          residual.observedOutputExprs0[0],
          residual.observedOutputExprs1[0]),
      makeEqualityExpr(
          residual.observedOutputExprs0[1],
          residual.observedOutputExprs1[1]));
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);

  KInductionProblem leaf = residual;
  configureOutputBatchProblem(leaf, residual, 0, 1);
  leaf.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The public conjunction is only the induction hypothesis.  The final-frame
  // bad predicate must remain the selected leaf output; otherwise this case
  // would try to prove the intentionally non-inductive second output too.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("source_outputs=2"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualBatchTriesStoredPublicHypothesisBeforeSplit) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
  }
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);

  KInductionProblem slice = residual;
  configureOutputBatchProblem(slice, residual, 0, 2);
  slice.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(slice, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The two-output slice needs the full four-output previous-frame public
  // hypothesis, but it can prove as a batch.  Trying that hypothesis before
  // recursive splitting avoids one-output proof repetition on AES-like groups.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("source_outputs=4"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("output range [0,1)"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSplitLeafSkipsLargerStoredFallbackAfterParentFailure) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
  }
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);

  KInductionProblem slice = residual;
  configureOutputBatchProblem(slice, residual, 0, 2);
  slice.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(slice, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The full residual public hypothesis is public-output-only and is tried at
  // the parent slice.  After that parent failure, children keep the smaller
  // parent public conjunction instead of replaying the wider stored fallback.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_NE(
      stderrOutput.find("range [0,2) source_outputs=4"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("range [0,1) source_outputs=2"),
      std::string::npos);
  EXPECT_EQ(
      detail::countTextOccurrences(stderrOutput, "source_outputs=4"),
      1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualBatchSkipsOversizedStoredPublicHypothesis) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(state0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(state1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
  }
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));
  residual.lazyTransitions->dualRailResidualPublicProperty = residual.property;
  residual.lazyTransitions->dualRailResidualPublicBad = residual.bad;
  residual.lazyTransitions->dualRailResidualPublicOutputCount = 129;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(residual, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Oversized remembered residual surfaces are not replayed at every recursive
  // AES-style batch.  The split still uses the smaller strict public
  // conjunction from the current four-output range.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(
      stderrOutput.find("source_outputs=129"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("range [0,2) source_outputs=4"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualLeafKeepsLocalPublicHypothesisWhenEnough) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(state0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(state1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
  }
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);

  KInductionProblem leaf = residual;
  configureOutputBatchProblem(leaf, residual, 0, 1);
  leaf.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // If the selected public output is already inductive by itself, keep that
  // smaller strict KI proof.  The full residual public conjunction remains only
  // a fallback for leaves that really need cross-output public history.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(
      stderrOutput.find("source_outputs=4"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualLeafCachesInconclusiveStoredPublicHypothesis) {
  KInductionProblem residual;
  residual.usesDualRailStateEncoding = true;
  residual.deferBaseCaseChecks = true;
  residual.lazyTransitions = std::make_shared<LazyTransitionStore>();
  constexpr size_t kOutputs = 4;
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    residual.state0Symbols.push_back(state0);
    residual.state1Symbols.push_back(state1);
    residual.allSymbols.push_back(state0);
    residual.allSymbols.push_back(state1);
    residual.transitions0.emplace_back(state0, BoolExpr::Var(state0));
    residual.transitions1.emplace_back(state1, BoolExpr::Var(state1));
    residual.observedOutputNames.push_back("out" + std::to_string(output));
    residual.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    residual.observedOutputExprs1.push_back(BoolExpr::Var(state1));
  }
  residual.property = BoolExpr::createTrue();
  for (size_t output = 0; output < residual.observedOutputExprs0.size(); ++output) {
    residual.property = BoolExpr::And(
        residual.property,
        makeEqualityExpr(
            residual.observedOutputExprs0[output],
            residual.observedOutputExprs1[output]));
  }
  residual.property = BoolExpr::simplify(residual.property);
  residual.bad = BoolExpr::simplify(BoolExpr::Not(residual.property));

  defaultOutputBatchingLimitsForProblem(residual);

  KInductionProblem leaf = residual;
  configureOutputBatchProblem(leaf, residual, 0, 1);
  leaf.deferBaseCaseChecks = true;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine firstEngine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto firstResult = firstEngine.run(0);
  KInductionEngine secondEngine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto secondResult = secondEngine.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The cache is only for repeated UNKNOWN leaves.  It must suppress the second
  // identical strengthened KI attempt without marking the output equivalent.
  EXPECT_EQ(firstResult.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(secondResult.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(
      detail::countTextOccurrences(stderrOutput, "source_outputs=4"),
      1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailStandaloneLeafSkipsOversizedStoredPublicHypothesis) {
  KInductionProblem leaf;
  leaf.usesDualRailStateEncoding = true;
  leaf.deferBaseCaseChecks = true;
  leaf.lazyTransitions = std::make_shared<LazyTransitionStore>();
  leaf.state0Symbols = {10};
  leaf.state1Symbols = {20};
  leaf.allSymbols = {10, 20};
  leaf.transitions0 = {{10, BoolExpr::Not(BoolExpr::Var(10))}};
  leaf.transitions1 = {{20, BoolExpr::Var(20)}};
  leaf.observedOutputNames = {"out0"};
  leaf.observedOutputExprs0 = {BoolExpr::Var(10)};
  leaf.observedOutputExprs1 = {BoolExpr::Var(20)};
  leaf.property = makeEqualityExpr(
      leaf.observedOutputExprs0[0], leaf.observedOutputExprs1[0]);
  leaf.bad = BoolExpr::simplify(BoolExpr::Not(leaf.property));
  leaf.lazyTransitions->dualRailResidualPublicProperty = leaf.property;
  leaf.lazyTransitions->dualRailResidualPublicBad = leaf.bad;
  leaf.lazyTransitions->dualRailResidualPublicOutputCount = 129;

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The local leaf is still strict KI.  Once it is UNKNOWN, do not replay an
  // oversized remembered AES-style public conjunction for every standalone
  // residual bit; that only returns UNKNOWN and dominates the workflow.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(
      stderrOutput.find("source_outputs=129"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailResidualLeafCachesLocalInconclusiveAttempt) {
  KInductionProblem leaf;
  leaf.usesDualRailStateEncoding = true;
  leaf.deferBaseCaseChecks = true;
  leaf.lazyTransitions = std::make_shared<LazyTransitionStore>();
  leaf.state0Symbols = {10};
  leaf.state1Symbols = {20};
  leaf.allSymbols = {10, 20};
  leaf.transitions0 = {{10, BoolExpr::Not(BoolExpr::Var(10))}};
  leaf.transitions1 = {{20, BoolExpr::Var(20)}};
  leaf.observedOutputNames = {"out0"};
  leaf.observedOutputExprs0 = {BoolExpr::Var(10)};
  leaf.observedOutputExprs1 = {BoolExpr::Var(20)};
  leaf.property = makeEqualityExpr(
      leaf.observedOutputExprs0[0], leaf.observedOutputExprs1[0]);
  leaf.bad = BoolExpr::simplify(BoolExpr::Not(leaf.property));

  const ScopedEnvVar secDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine firstEngine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto firstResult = firstEngine.run(1);
  KInductionEngine secondEngine(leaf, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto secondResult = secondEngine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Reusing a cached inconclusive leaf is a runtime cache only.  The second
  // identical strict KI attempt should not rebuild the induction step, and it
  // must still report inconclusive rather than covered.
  EXPECT_EQ(firstResult.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(firstResult.bound, 1u);
  EXPECT_EQ(secondResult.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(secondResult.bound, 1u);
  EXPECT_EQ(
      detail::countTextOccurrences(stderrOutput, "k-induction step k=1 begin"),
      1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSmallOutputBatchKeepsSimplePathBeforeDirectCdclProfile) {
  KInductionProblem problem =
      makeDualRailLocalFalseInvariantProblemForTest(/*outputCount=*/2);
  problem.originalObservedOutputCount = 33;

  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto proofStatus = proveByInductionStatus(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      1,
      std::nullopt);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Tiny strict dual-rail batches still fit the simple-path strengthening. Do
  // not switch them to the direct-CDCL profile that is reserved for compact
  // cones after simple-path has been suppressed.
  EXPECT_EQ(proofStatus, InductionProofStatus::Proved);
  EXPECT_NE(
      stderrOutput.find("k-induction simple path states="),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("k-induction compact dual-rail direct profile"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("direct_cdcl=1"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSmallDeferredLeafUsesSimplePathWithoutLimit) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.deferBaseCaseChecks = true;
  problem.originalObservedOutputCount = 33;

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto proofStatus = proveByInductionStatus(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      1,
      std::nullopt);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Shared-base output batching proves split leaves with the base check
  // deferred to the full output set.  When the reduced rail cone is small, keep
  // the strict simple-path strengthening instead of switching to the direct
  // no-simple-path CDCL profile.
  EXPECT_EQ(proofStatus, InductionProofStatus::Proved);
  EXPECT_NE(
      stderrOutput.find("k-induction simple path states="),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("k-induction compact dual-rail direct profile"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("direct_cdcl=1"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailWideOriginalSmallDeferredLeafUsesDefaultCap) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.deferBaseCaseChecks = true;
  problem.originalObservedOutputCount = 129;

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // AES residual leaves inherit a wide original output count.  Keep those
  // leaves resource-bounded by default so a hard output cannot monopolize the
  // workflow, while still adding loop-free simple-path strengthening when the
  // reduced rail cone is below the state threshold.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("k-induction simple path states="),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCompactOriginalLargeDeferredLeafKeepsDefaultCapForLargeRailSurface) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();
  problem.deferBaseCaseChecks = true;
  problem.originalObservedOutputCount = 34;
  for (size_t index = 0; index < 300; ++index) {
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + index * 2, 1001 + index * 2});
  }

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Keep the default cap once a deferred leaf inherits a large rail-state
  // surface.  The exact COI may be small, but removing this cap lets one hard
  // residual leaf dominate the dual-rail KI workflow.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(
      stderrOutput.find("compact deferred leaf exact coi unbounded"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailWideDeferredEightOutputBatchUsesDefaultCap) {
  KInductionProblem problem =
      makeDualRailLocalFalseInvariantProblemForTest(/*outputCount=*/8);
  problem.deferBaseCaseChecks = true;
  problem.originalObservedOutputCount = 129;

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // AES residuals arrive as 8-output batches.  The first strict KI attempt is
  // deliberately bounded; if it is UNKNOWN, recursive splitting continues with
  // the parent public-output conjunction as the child induction hypothesis.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailWideSplitUsesParentPublicConjunctionHypothesis) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.originalObservedOutputCount = 129;
  constexpr size_t kOutputs = 8;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    problem.state0Symbols.push_back(state0);
    problem.state1Symbols.push_back(state1);
    problem.allSymbols.push_back(state0);
    problem.allSymbols.push_back(state1);
    problem.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    problem.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    problem.observedOutputNames.push_back("out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  problem.initialCondition = BoolExpr::simplify(initial);
  problem.initializedStateCount = kOutputs * 2;
  problem.totalStateCount = kOutputs * 2;
  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < problem.observedOutputExprs0.size(); ++output) {
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(
            problem.observedOutputExprs0[output],
            problem.observedOutputExprs1[output]));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Each output equality depends on another public output's previous equality.
  // Recursive splitting must therefore keep the parent public conjunction as
  // the induction hypothesis; no cross-design internal state equality is used.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("dual-rail public conjunction hypothesis"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailWideBatchesUseFullPublicConjunctionHypothesis) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  constexpr size_t kOutputs = 40;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    problem.state0Symbols.push_back(state0);
    problem.state1Symbols.push_back(state1);
    problem.allSymbols.push_back(state0);
    problem.allSymbols.push_back(state1);
    problem.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    problem.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    problem.observedOutputNames.push_back("out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  problem.initialCondition = BoolExpr::simplify(initial);
  problem.initializedStateCount = kOutputs * 2;
  problem.totalStateCount = kOutputs * 2;
  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < problem.observedOutputExprs0.size(); ++output) {
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(
            problem.observedOutputExprs0[output],
            problem.observedOutputExprs1[output]));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The first 8-output batch depends on equality of output 8 in the previous
  // frame, so per-batch history is not enough.  Use the full public SEC
  // conjunction as the strict KI hypothesis across initial batches.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("source_outputs=40"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCompactPublicSurfaceRespectsLargeStateGuard) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  constexpr size_t kOutputs = 40;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    problem.state0Symbols.push_back(state0);
    problem.state1Symbols.push_back(state1);
    problem.allSymbols.push_back(state0);
    problem.allSymbols.push_back(state1);
    problem.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    problem.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    problem.observedOutputNames.push_back("out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  for (size_t index = 0; index < 3000; ++index) {
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + index * 2, 1001 + index * 2});
  }
  problem.initialCondition = BoolExpr::simplify(initial);
  problem.initializedStateCount = kOutputs * 2;
  problem.totalStateCount = kOutputs * 2;
  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < problem.observedOutputExprs0.size(); ++output) {
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(
            problem.observedOutputExprs0[output],
            problem.observedOutputExprs1[output]));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Large unrelated rail-state arrays make the full public hypothesis too
  // expensive to replay into every split.  Keep strict KI on the local batch
  // instead of rebuilding the 40-output source hypothesis.
  EXPECT_NE(result.status, KInductionStatus::Different);
  EXPECT_EQ(
      stderrOutput.find("source_outputs=40"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCompactStoredPublicHypothesisRespectsLargeStateGuard) {
  KInductionProblem fullProblem;
  fullProblem.usesDualRailStateEncoding = true;
  constexpr size_t kOutputs = 40;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    fullProblem.state0Symbols.push_back(state0);
    fullProblem.state1Symbols.push_back(state1);
    fullProblem.allSymbols.push_back(state0);
    fullProblem.allSymbols.push_back(state1);
    fullProblem.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    fullProblem.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    fullProblem.observedOutputNames.push_back("out" + std::to_string(output));
    fullProblem.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    fullProblem.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  for (size_t index = 0; index < 3000; ++index) {
    fullProblem.dualRailStatePairs.push_back(
        DualRailSymbolPair{1000 + index * 2, 1001 + index * 2});
  }
  fullProblem.initialCondition = BoolExpr::simplify(initial);
  fullProblem.initializedStateCount = kOutputs * 2;
  fullProblem.totalStateCount = kOutputs * 2;
  fullProblem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < fullProblem.observedOutputExprs0.size(); ++output) {
    fullProblem.property = BoolExpr::And(
        fullProblem.property,
        makeEqualityExpr(
            fullProblem.observedOutputExprs0[output],
            fullProblem.observedOutputExprs1[output]));
  }
  fullProblem.property = BoolExpr::simplify(fullProblem.property);
  fullProblem.bad = BoolExpr::simplify(BoolExpr::Not(fullProblem.property));
  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->dualRailResidualPublicProperty = fullProblem.property;
  lazyTransitions->dualRailResidualPublicBad = fullProblem.bad;
  lazyTransitions->dualRailResidualPublicOutputCount = kOutputs;
  fullProblem.lazyTransitions = lazyTransitions;

  KInductionProblem batchProblem = fullProblem;
  configureOutputBatchProblem(batchProblem, fullProblem, 0, 8);
  batchProblem.lazyTransitions = lazyTransitions;

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(batchProblem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Strategy residual batching may remember the full public residual surface,
  // but large rail-state surfaces should not replay that stored hypothesis into
  // each split batch.  This preserves strict KI while avoiding AES-sized
  // rebuilds at every recursive level.
  EXPECT_NE(result.status, KInductionStatus::Different);
  EXPECT_EQ(
      stderrOutput.find("source_outputs=40"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCompactSplitUsesPublicConjunctionHypothesis) {
  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  constexpr size_t kOutputs = 2;
  BoolExpr* initial = BoolExpr::createTrue();
  for (size_t output = 0; output < kOutputs; ++output) {
    const size_t state0 = 10 + output;
    const size_t state1 = 100 + output;
    const size_t next0 = 10 + ((output + 1) % kOutputs);
    const size_t next1 = 100 + ((output + 1) % kOutputs);
    problem.state0Symbols.push_back(state0);
    problem.state1Symbols.push_back(state1);
    problem.allSymbols.push_back(state0);
    problem.allSymbols.push_back(state1);
    problem.transitions0.emplace_back(state0, BoolExpr::Var(next0));
    problem.transitions1.emplace_back(state1, BoolExpr::Var(next1));
    problem.observedOutputNames.push_back("out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(state0));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(state1));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state0)));
    initial = BoolExpr::And(initial, BoolExpr::Not(BoolExpr::Var(state1)));
  }
  problem.initialCondition = BoolExpr::simplify(initial);
  problem.initializedStateCount = kOutputs * 2;
  problem.totalStateCount = kOutputs * 2;
  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < problem.observedOutputExprs0.size(); ++output) {
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(
            problem.observedOutputExprs0[output],
            problem.observedOutputExprs1[output]));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Decomposed KI for a compact public conjunction is still strict KI: each
  // output depends on the other output's previous equality, so each split must
  // prove under the full public-output induction hypothesis and the engine
  // accepts only after all splits plus the shared base check.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("dual-rail public conjunction hypothesis"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCompactBatchUsesBoundedStrictKInductionByDefault) {
  KInductionProblem problem =
      makeDualRailLocalFalseInvariantProblemForTest(/*outputCount=*/2);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "");
  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Compact multi-output batches may still prove by propagation, but their
  // first strict KI attempt must use the bounded batch path so hard conjunctions
  // split instead of monopolizing the workflow.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailBatchedKInductionChecksSharedBaseAfterSliceProofs) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  constexpr size_t invariantState = 3;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state, invariantState};
  problem.allSymbols = {state, invariantState};
  problem.initialCondition = BoolExpr::Var(state);
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{state, BoolExpr::Var(state)}};
  problem.observedOutputNames = {"out0", "out1"};
  problem.observedOutputExprs0 = {BoolExpr::Var(state), BoolExpr::Var(state)};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // The induction step can prove that "state is false" is invariant, but the
  // initial condition sets state true.  Batched dual-rail KI may defer per-slice
  // base checks for runtime, but it must still validate the shared full-output
  // base prefix before reporting equivalence.
  EXPECT_EQ(result.status, KInductionStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.witness->badFrame, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BaseCaseSolverFindsObservationOnlyProbeAtFrontier) {
  KInductionProblem problem;
  constexpr size_t input = 2;
  constexpr size_t state0 = 3;
  constexpr size_t state1 = 4;
  problem.environmentInputNames = {"in"};
  problem.inputSymbols = {input};
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.allSymbols = {input, state0, state1};
  problem.transitions0 = {{state0, BoolExpr::createFalse()}};
  problem.transitions1 = {{state1, BoolExpr::createFalse()}};
  problem.observedOutputNames = {"state_out", "probe"};
  problem.observedOutputExprs0 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::Var(input)};
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  EXPECT_FALSE(findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0).has_value());
  const auto witness = findBaseCounterexample(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1);

  // Shared KI base validation must include the proved frontier. This exact
  // top-output probe is invisible at k=0 under observation-only startup, but a
  // real SEC counterexample appears as soon as frame 1 is checked.
  ASSERT_TRUE(witness.has_value());
  EXPECT_EQ(witness->badFrame, 1u);
  ASSERT_EQ(witness->outputMismatches.size(), 1u);
  EXPECT_EQ(witness->outputMismatches[0].signal, "probe");
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionValidatesConcreteBaseAfterResetBootstrapProof) {
  KInductionProblem problem;
  constexpr size_t reset = 2;
  constexpr size_t state0 = 3;
  constexpr size_t state1 = 4;
  constexpr size_t probe = 5;
  problem.environmentInputNames = {"reset", "probe"};
  problem.inputSymbols = {reset, probe};
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.allSymbols = {reset, state0, state1, probe};
  problem.totalStateCount = 2;
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.bootstrapStateAssignments = {{state0, false}};
  problem.transitions0 = {{state0, BoolExpr::createFalse()}};
  problem.transitions1 = {{state1, BoolExpr::createFalse()}};
  problem.observedOutputNames = {"probe_out"};
  problem.observedOutputExprs0 = {BoolExpr::createFalse()};
  problem.observedOutputExprs1 = {BoolExpr::Var(probe)};
  problem.bad = BoolExpr::Var(probe);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = BoolExpr::createTrue();
  problem.inductionBad = BoolExpr::createFalse();

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // A strengthened induction certificate is not itself a SEC result. The
  // engine must still check the real top-output base predicate at the proved
  // frontier before reporting equivalence.
  EXPECT_EQ(result.status, KInductionStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.witness->badFrame, 1u);
  ASSERT_EQ(result.witness->outputMismatches.size(), 1u);
  EXPECT_EQ(result.witness->outputMismatches[0].signal, "probe_out");
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailBatchedKInductionAllowsKissatPropagationUnderBatchLimit) {
  KInductionProblem problem =
      makeDualRailLocalFalseInvariantProblemForTest(/*outputCount=*/2);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "100");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "100");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The cap is still applied to decisions, but this small invariant is solved
  // by propagation.  Keep the test as a guard that the KISSAT dual-rail path
  // remains a valid proof route after removing the old CaDiCaL detour.
  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("k-induction direct dual-rail capped proof profile"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailKInductionUsesBatchedLazyTransitionSupport) {
  KInductionProblem problem;
  constexpr size_t localState = 2;
  constexpr size_t railOne = 10;
  constexpr size_t railZero = 11;
  constexpr size_t targetBase = 100;
  constexpr size_t targetPairs = 12;
  BoolExpr* localNext = BoolExpr::Var(localState);

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->dualRailStateByLocalSymbolByDesign[0].emplace(
      localState, DualRailSymbolPair{railOne, railZero});
  lazyTransitions->sourceByStateSymbol.emplace(
      railOne, LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailOne});
  lazyTransitions->sourceByStateSymbol.emplace(
      railZero, LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailZero});

  problem.usesDualRailStateEncoding = true;
  problem.lazyTransitions = lazyTransitions;
  problem.state0Symbols = {railOne, railZero};
  problem.dualRailStatePairs.push_back(DualRailSymbolPair{railOne, railZero});
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Var(railOne), BoolExpr::Not(BoolExpr::Var(railZero)));
  problem.property =
      BoolExpr::And(BoolExpr::Var(railOne), BoolExpr::Not(BoolExpr::Var(railZero)));
  for (size_t index = 0; index < targetPairs; ++index) {
    const size_t targetOne = targetBase + index * 2;
    const size_t targetZero = targetOne + 1;
    problem.state0Symbols.push_back(targetOne);
    problem.state0Symbols.push_back(targetZero);
    problem.dualRailStatePairs.push_back(DualRailSymbolPair{targetOne, targetZero});
    lazyTransitions->sourceByStateSymbol.emplace(
        targetOne,
        LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailOne});
    lazyTransitions->sourceByStateSymbol.emplace(
        targetZero,
        LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailZero});
    problem.initialCondition = BoolExpr::And(
        problem.initialCondition,
        BoolExpr::And(BoolExpr::Var(targetOne),
                      BoolExpr::Not(BoolExpr::Var(targetZero))));
    problem.property = BoolExpr::And(
        problem.property,
        BoolExpr::And(BoolExpr::Var(targetOne),
                      BoolExpr::Not(BoolExpr::Var(targetZero))));
  }
  problem.allSymbols = problem.state0Symbols;
  problem.initializedStateCount = problem.state0Symbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  // KI/IMC COI construction should use the resolver's frame-wide support
  // collector.  The old per-target path filled this lazy cache once for every
  // rail target, which dominated Ibex dual-rail IMC before SAT solving.
  EXPECT_TRUE(lazyTransitions->supportByStateSymbol.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionReusesTransitionSupportCacheAcrossDepths) {
  KInductionProblem problem = makeDualRailLocalFalseInvariantProblemForTest();

  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          1,
          std::nullopt),
      InductionProofStatus::Proved);
  const auto firstCache = problem.inductionTransitionSupportCache;
  ASSERT_TRUE(firstCache);

  EXPECT_EQ(
      proveByInductionStatus(
          problem,
          KEPLER_FORMAL::Config::SolverType::KISSAT,
          2,
          std::nullopt),
      InductionProofStatus::Proved);

  // Increasing-k retries on the same strict KI problem should reuse the exact
  // transition-target support cache; only the SAT formula is rebuilt for the
  // new depth.
  EXPECT_EQ(problem.inductionTransitionSupportCache.get(), firstCache.get());
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionTracksExactTransitionFrameSupport) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  constexpr size_t complementedState = 3;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state, complementedState};
  problem.allSymbols = {state, complementedState};
  problem.complementedStatePairs0 = {{state, complementedState}};
  problem.transitions0 = {{state, BoolExpr::createFalse()}};
  problem.property = BoolExpr::Not(BoolExpr::Var(state));
  problem.bad = BoolExpr::Var(state);

  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto proofStatus = proveByInductionStatus(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      1,
      std::nullopt);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // A constant transition still has a target equality, but it reads no frame
  // leaves.  KI uses that exact frame support to avoid building wide leaf maps
  // for unrelated symbols while preserving the same transition obligation.
  EXPECT_EQ(proofStatus, InductionProofStatus::Proved);
  EXPECT_NE(
      stderrOutput.find("transition_targets=1 transition_support=0"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionUsesTransitionNodeCountReserveHint) {
  KInductionProblem problem;
  constexpr size_t state0 = 2;
  constexpr size_t state1 = 3;
  constexpr size_t inputA = 4;
  constexpr size_t inputB = 5;
  BoolExpr* sharedCone =
      makeRepeatedSmallSupportCone(inputA, inputB, /*depth=*/24);
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.inputSymbols = {inputA, inputB};
  problem.allSymbols = {state0, state1, inputA, inputB};
  problem.transitions0 = {{state0, sharedCone}};
  problem.transitions1 = {{state1, sharedCone}};
  problem.property = makeEqualityExpr(BoolExpr::Var(state0), BoolExpr::Var(state1));
  problem.bad = BoolExpr::Not(problem.property);

  const ScopedEnvVar coiDiag("KEPLER_SEC_KI_COI_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto proofStatus = proveByInductionStatus(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      1,
      std::nullopt);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The strict KI transition relation still uses the exact frame support for
  // leaves, but the encoder now reserves from the transition DAG node count so
  // deep small-support cones do not repeatedly grow their SAT-side cache.
  EXPECT_EQ(proofStatus, InductionProofStatus::Proved);
  EXPECT_NE(
      stderrOutput.find("k-induction transition node reserve"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("support=2"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailBatchedKInductionReturnsInconclusiveOnDecisionBudget) {
  KInductionProblem problem;
  constexpr size_t state0 = 2;
  constexpr size_t state1 = 3;
  constexpr size_t freeInput0 = 4;
  constexpr size_t freeInput1 = 5;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.inputSymbols = {freeInput0, freeInput1};
  problem.allSymbols = {state0, state1, freeInput0, freeInput1};
  problem.transitions0 = {{state0, BoolExpr::Var(freeInput0)}};
  problem.transitions1 = {{state1, BoolExpr::Var(freeInput1)}};
  problem.observedOutputNames = {"out0", "out1"};
  problem.observedOutputExprs0 = {
      BoolExpr::Var(state0), BoolExpr::Not(BoolExpr::Var(state0))};
  problem.observedOutputExprs1 = {
      BoolExpr::Var(state1), BoolExpr::Not(BoolExpr::Var(state1))};
  problem.property = BoolExpr::And(
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]),
      makeEqualityExpr(problem.observedOutputExprs0[1],
                       problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // Hard residual dual-rail outputs are allowed to stay uncovered, but they
  // must not block the workflow once the configured SAT decision budget is hit.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailHugeDeferredLeafStopsAtFirstResourceLimit) {
  KInductionProblem problem;
  constexpr size_t kStatePairs = 45096;
  constexpr size_t kFirstOneRail = 2;
  constexpr size_t kSecondOneRail = 4;
  problem.usesDualRailStateEncoding = true;
  problem.deferBaseCaseChecks = true;
  problem.state0Symbols.reserve(kStatePairs * 2);
  problem.allSymbols.reserve(kStatePairs * 2);
  for (size_t index = 0; index < kStatePairs; ++index) {
    const size_t oneRail = 2 + index * 2;
    const size_t zeroRail = oneRail + 1;
    problem.state0Symbols.push_back(oneRail);
    problem.state0Symbols.push_back(zeroRail);
    problem.allSymbols.push_back(oneRail);
    problem.allSymbols.push_back(zeroRail);
    problem.dualRailStatePairs.push_back(DualRailSymbolPair{oneRail, zeroRail});
    problem.transitions0.emplace_back(oneRail, BoolExpr::Var(oneRail));
    problem.transitions0.emplace_back(zeroRail, BoolExpr::Var(zeroRail));
  }
  problem.observedOutputExprs0 = {BoolExpr::Var(kFirstOneRail)};
  problem.observedOutputExprs1 = {BoolExpr::Var(kSecondOneRail)};
  problem.property =
      makeEqualityExpr(problem.observedOutputExprs0[0],
                       problem.observedOutputExprs1[0]);
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(8);

  // A capped UNKNOWN on a Swerv/BP-sized deferred residual leaf is not a proof.
  // It should be reported as uncovered immediately instead of rebuilding the
  // same huge strict-KI obligation at larger k values.
  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineFindsReachableBadState) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, KInductionStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.witness->badFrame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineDiagnosticsCoverCounterexampleAndInconclusivePaths) {
  {
    KInductionProblem problem;
    problem.allSymbols = {2};
    problem.bad = BoolExpr::createTrue();
    problem.property = BoolExpr::createFalse();
    problem.inductionProperty = problem.property;
    problem.inductionBad = problem.bad;

    const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
    testing::internal::CaptureStderr();
    KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto result = engine.run(3);
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    EXPECT_EQ(result.status, KInductionStatus::Different);
    EXPECT_EQ(result.bound, 0u);
    EXPECT_NE(
        stderrOutput.find("SEC diag: k-induction base k=0 found cex"),
        std::string::npos);
  }

  {
    KInductionProblem problem;
    problem.state0Symbols = {2};
    problem.allSymbols = {2};
    problem.transitions0.emplace_back(2, BoolExpr::createTrue());
    problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
    problem.initializedStateCount = 1;
    problem.totalStateCount = 1;
    problem.bad = BoolExpr::Var(2);
    problem.property = BoolExpr::Not(problem.bad);
    problem.inductionProperty = problem.property;
    problem.inductionBad = problem.bad;

    const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
    testing::internal::CaptureStderr();
    KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto result = engine.run(3);
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    EXPECT_EQ(result.status, KInductionStatus::Different);
    EXPECT_EQ(result.bound, 1u);
    EXPECT_NE(
        stderrOutput.find("SEC diag: k-induction base k=1 found cex"),
        std::string::npos);
  }

  {
    const auto problem = buildLinearChainSecProblem(6);

    const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
    testing::internal::CaptureStderr();
    KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
    const auto result = engine.run(4);
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
    EXPECT_EQ(result.bound, 4u);
    EXPECT_NE(
        stderrOutput.find("SEC diag: k-induction step k=4 inconclusive"),
        std::string::npos);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineProvesEquivalentWithExactInterpolant) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.allSymbols = {2, 3};
  problem.transitions0.emplace_back(2, BoolExpr::Var(3));
  problem.transitions0.emplace_back(3, BoolExpr::createFalse());
  problem.initialCondition =
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineUsesValidatedSharedStrengtheningInvariant) {
  KInductionProblem problem;
  problem.observedOutputNames = {"out"};
  problem.state0Symbols = {2, 3};
  problem.state1Symbols = {4, 5};
  problem.allSymbols = {2, 3, 4, 5};
  problem.observedOutputExprs0 = {BoolExpr::Var(2)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{2, BoolExpr::Var(3)}, {3, BoolExpr::Var(3)}};
  problem.transitions1 = {{4, BoolExpr::Var(5)}, {5, BoolExpr::Var(5)}};
  problem.initialCondition = BoolExpr::And(
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3))),
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(4)), BoolExpr::Not(BoolExpr::Var(5))));
  problem.initializedStateCount = 4;
  problem.totalStateCount = 4;
  problem.property =
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4)));
  problem.bad = BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4));
  problem.inductionProperty = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4))),
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(3), BoolExpr::Var(5))));
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineUsesObservationOnlyFrontierWithoutExplicitInit) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::Var(2));
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcDerivesRelationWithoutCrossDesignStateAssumptions) {
  const KInductionProblem problem = buildCraigResetSecProblem(true);

  CraigInterpolatingModelChecker checker(problem);
  const CraigImcResult result = checker.run(4);

  // The two state symbols are deliberately unrelated in the problem. Their
  // equality may appear only as a consequence of the reset and transition
  // clauses in CaDiCaL's UNSAT proof, never as an internal-name assumption.
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
  EXPECT_GE(result.iterations, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSimplifiesRedundantInterpolantClauses) {
  InterpolantRegion region;
  region.type = InterpolantRegion::Type::Normal;
  region.root = {true, 10, true};
  region.definitionLiterals = {
      {true, 10, true},
      {true, 11, true},
      {true, 10, true},
      {true, 10, true},
      {true, 12, true},
      {true, 12, false}};
  region.definitionClauseEnds = {2, 3, 4, 6};

  const InterpolantRegion simplified =
      simplifyCraigInterpolantRegion(std::move(region));

  // This is the IMC-local version of McMillan's redundant-interpolant cleanup:
  // remove duplicate clauses, tautologies, and clauses subsumed by a smaller
  // clause before future Craig iterations keep re-instantiating them.
  ASSERT_EQ(simplified.type, InterpolantRegion::Type::Normal);
  EXPECT_EQ(simplified.definitionClauseEnds.size(), 1u);
  ASSERT_EQ(simplified.definitionLiterals.size(), 1u);
  EXPECT_TRUE(simplified.definitionLiterals.front().isState);
  EXPECT_EQ(simplified.definitionLiterals.front().index, 10u);
  EXPECT_TRUE(simplified.definitionLiterals.front().positive);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcCompactsRedundantReachableRegions) {
  constexpr size_t state = 10;
  KInductionProblem problem;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  const std::unordered_set<size_t> trackedStates = {state};
  const std::vector<InterpolantRegion> helperRegions;
  std::vector<InterpolantRegion> reachableRegions = {
      makeStateLiteralCraigRegion(state, true),
      makeStateLiteralCraigRegion(state, true),
      makeStateLiteralCraigRegion(state, false)};

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  const size_t removed = compactCraigReachableRegions(
      problem,
      trackedStates,
      helperRegions,
      reachableRegions,
      /*compactionStart=*/1,
      /*candidateLimit=*/4);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The first x region is contained in the union of the duplicate x and !x.
  // Removing only one region per pass keeps duplicate regions from justifying
  // each other's deletion in the same compaction sweep.
  EXPECT_EQ(removed, 1u);
  ASSERT_EQ(reachableRegions.size(), 2u);
  EXPECT_NE(
      stderrOutput.find("imc Craig compacted reachable regions 3->2"),
      std::string::npos)
      << stderrOutput;
  testing::internal::CaptureStderr();
  EXPECT_EQ(
      compactCraigReachableRegions(
          problem,
          trackedStates,
          helperRegions,
          reachableRegions,
          /*compactionStart=*/1,
          /*candidateLimit=*/4),
      0u);
  testing::internal::GetCapturedStderr();
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesMcMillanFixedpointContainment) {
  const KInductionProblem problem = buildCraigResetSecProblem(true);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(problem);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
  // max_k is the Craig lookahead. The paper's single loop may still execute
  // several Q := Q OR I passes before that lookahead changes.
  EXPECT_NE(
      stderrOutput.find("lookahead=1 q_pass=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig fixedpoint containment"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig incremental inductiveness"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcReportsGrowthBudgetBeforeFixedpointContainment) {
  const KInductionProblem problem = buildCraigResetSecProblem(true);
  CraigImcOptions options;
  options.growthBudget.enabled = true;
  options.growthBudget.maxQExpansionPass = 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  const std::unordered_set<size_t> initialTrackedStates(
      problem.state0Symbols.begin(), problem.state0Symbols.end());

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The budget is not an equivalence result. It is a caller-visible signal that
  // a large dual-rail output batch should be split and retried as strict IMC.
  EXPECT_EQ(result.status, CraigImcStatus::BudgetExceeded);
  EXPECT_NE(
      stderrOutput.find("imc Craig growth budget exceeded reason=q_pass"),
      std::string::npos)
      << stderrOutput;
}

KInductionProblem buildCraigAuxiliaryConstantProblemForTest() {
  constexpr size_t stableState = 2;
  constexpr size_t unstableState = 3;
  constexpr size_t input = 4;

  KInductionProblem problem;
  problem.inputSymbols = {input};
  problem.state0Symbols = {stableState, unstableState};
  problem.allSymbols = {stableState, unstableState, input};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {
      {stableState, false},
      {unstableState, false}};
  problem.transitions0 = {
      {stableState, BoolExpr::createFalse()},
      {unstableState, BoolExpr::Var(input)}};
  problem.bad = BoolExpr::Var(stableState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigAuxiliaryConstantGatedConeProblemForTest(
    size_t coneStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t guardState = 3;
  constexpr size_t firstConeState = 4;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, guardState};
  problem.allSymbols = {badState, guardState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {guardState, false}};

  std::vector<size_t> coneStates;
  coneStates.reserve(coneStateCount);
  for (size_t index = 0; index < coneStateCount; ++index) {
    const size_t symbol = firstConeState + index;
    coneStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
  }

  problem.transitions0 = {
      {badState,
       BoolExpr::And(BoolExpr::Var(guardState),
                     makeConjunctionOfVars(coneStates))},
      {guardState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigResetGatedConeProblemForTest(
    size_t coneStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t resetInput = 3;
  constexpr size_t firstConeState = 4;

  KInductionProblem problem;
  problem.inputSymbols = {resetInput};
  problem.resetBootstrapInputs = {{resetInput, true}};
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState};
  problem.allSymbols = {badState, resetInput};
  problem.bootstrapStateAssignments = {{badState, false}};

  std::vector<size_t> coneStates;
  coneStates.reserve(coneStateCount);
  for (size_t index = 0; index < coneStateCount; ++index) {
    const size_t symbol = firstConeState + index;
    coneStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
  }

  problem.transitions0 = {
      {badState,
       BoolExpr::And(BoolExpr::Var(resetInput),
                     makeConjunctionOfVars(coneStates))}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigAuxiliaryEqualityProblemForTest() {
  constexpr size_t lhsState = 2;
  constexpr size_t rhsState = 3;
  constexpr size_t unrelatedState = 4;
  constexpr size_t input = 5;

  KInductionProblem problem;
  problem.inputSymbols = {input};
  problem.state0Symbols = {lhsState, rhsState, unrelatedState};
  problem.allSymbols = {lhsState, rhsState, unrelatedState, input};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {
      {lhsState, false},
      {rhsState, false},
      {unrelatedState, false}};
  problem.transitions0 = {
      {lhsState, BoolExpr::Var(input)},
      {rhsState, BoolExpr::Var(input)},
      {unrelatedState, BoolExpr::Not(BoolExpr::Var(input))}};
  problem.property =
      makeEqualityExpr(BoolExpr::Var(lhsState), BoolExpr::Var(rhsState));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigCrossDesignAuxiliaryEqualityProblemForTest() {
  constexpr size_t state0 = 2;
  constexpr size_t state1 = 3;
  constexpr size_t input = 4;

  KInductionProblem problem;
  problem.inputSymbols = {input};
  problem.state0Symbols = {state0};
  problem.state1Symbols = {state1};
  problem.allSymbols = {state0, state1, input};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {{state0, false}, {state1, false}};
  problem.transitions0 = {{state0, BoolExpr::Var(input)}};
  problem.transitions1 = {{state1, BoolExpr::Var(input)}};
  problem.property =
      makeEqualityExpr(BoolExpr::Var(state0), BoolExpr::Var(state1));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount =
      problem.state0Symbols.size() + problem.state1Symbols.size();
  return problem;
}

KInductionProblem buildCraigLocalAuxiliaryEqualityProblemForTest(
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t lhsState = 3;
  constexpr size_t rhsState = 4;
  constexpr size_t input = 5;
  constexpr size_t firstPaddingState = 6;

  KInductionProblem problem;
  problem.inputSymbols = {input};
  problem.state0Symbols = {badState, lhsState, rhsState};
  problem.allSymbols = {badState, lhsState, rhsState, input};
  problem.resetBootstrapCycles = 1;
  problem.bootstrapStateAssignments = {
      {badState, false},
      {lhsState, false},
      {rhsState, false}};
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  // lhsState and rhsState are not constants, but they start equal and share the
  // same next-state function.  With the oversized padding the global auxiliary
  // pass must skip, so only local equality mining can keep badState out without
  // importing the lhs/rhs support into the Craig projection.
  problem.transitions0 = {
      {badState,
       BoolExpr::Not(makeEqualityExpr(
           BoolExpr::Var(lhsState), BoolExpr::Var(rhsState)))},
      {lhsState, BoolExpr::Var(input)},
      {rhsState, BoolExpr::Var(input)}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigAuxiliaryCandidateGuardProblemForTest(
    size_t candidateCount) {
  constexpr size_t firstState = 2;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols.reserve(candidateCount);
  problem.allSymbols.reserve(candidateCount);
  problem.bootstrapStateAssignments.reserve(candidateCount);
  for (size_t index = 0; index < candidateCount; ++index) {
    const size_t symbol = firstState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  // Keep only the first state in the property so the test exercises the
  // auxiliary-candidate guard without building a large Craig proof.
  problem.transitions0 = {{firstState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(firstState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigLocalAuxiliaryInvariantProblemForTest(
    size_t noiseStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t guardState = 3;
  constexpr size_t firstNoiseState = 4;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, guardState};
  problem.allSymbols = {badState, guardState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {guardState, false}};
  for (size_t index = 0; index < noiseStateCount; ++index) {
    const size_t symbol = firstNoiseState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  // The property state can only become bad through guardState.  The oversized
  // bootstrap vector forces global auxiliary mining to skip, so the proof needs
  // the local Craig projection to prove guardState is a stable constant.
  problem.transitions0 = {
      {badState, BoolExpr::Var(guardState)},
      {guardState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigAuxiliaryReuseAcrossOutputsProblemForTest(
    size_t noiseStateCount) {
  constexpr size_t outputCount = 60;
  constexpr size_t firstBadState = 2;
  constexpr size_t guardState = firstBadState + outputCount;
  constexpr size_t firstNoiseState = guardState + 1;

  KInductionProblem problem;
  problem.usesDualRailStateEncoding = true;
  problem.resetBootstrapCycles = 1;
  for (size_t output = 0; output < outputCount; ++output) {
    const size_t badState = firstBadState + output;
    problem.state0Symbols.push_back(badState);
    problem.allSymbols.push_back(badState);
    problem.bootstrapStateAssignments.push_back({badState, false});
    problem.transitions0.emplace_back(badState, BoolExpr::Var(guardState));
    problem.observedOutputNames.push_back(
        "aux_reuse_out" + std::to_string(output));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(badState));
    problem.observedOutputExprs1.push_back(BoolExpr::createFalse());
  }
  problem.state0Symbols.push_back(guardState);
  problem.allSymbols.push_back(guardState);
  problem.bootstrapStateAssignments.push_back({guardState, false});
  for (size_t index = 0; index < noiseStateCount; ++index) {
    const size_t symbol = firstNoiseState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  // All outputs depend on the same stable guard.  The first output proves the
  // guard as a local auxiliary constant after global mining skips; the second
  // output should seed that fact from the saved Craig helper instead of mining
  // it again.
  problem.transitions0.emplace_back(guardState, BoolExpr::createFalse());
  problem.property = BoolExpr::createTrue();
  for (size_t output = 0; output < outputCount; ++output) {
    problem.property = BoolExpr::And(
        problem.property,
        makeEqualityExpr(problem.observedOutputExprs0[output],
                         problem.observedOutputExprs1[output]));
  }
  problem.property = BoolExpr::simplify(problem.property);
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigComplementLocalAuxiliaryProblemForTest(
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t primaryRailState = 3;
  constexpr size_t complementRailState = 4;
  constexpr size_t firstPaddingState = 5;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, primaryRailState, complementRailState};
  problem.allSymbols = {badState, primaryRailState, complementRailState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {primaryRailState, false},
      {complementRailState, true}};
  problem.complementedStatePairs0.push_back(
      {primaryRailState, complementRailState});
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  // The bad transition only mentions the complement rail, while only the
  // primary rail has an explicit next-state function.  Local auxiliary mining
  // must use same-design Q/QN semantics to prove and apply complement constants
  // without growing the Craig projection.
  problem.transitions0 = {
      {badState, BoolExpr::Not(BoolExpr::Var(complementRailState))},
      {primaryRailState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigSelfPreservingLocalAuxiliaryPriorityProblemForTest(
    size_t noiseStateCount,
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t firstNoiseState = 3;

  const size_t guardState = firstNoiseState + noiseStateCount;
  const size_t firstPaddingState = guardState + 1;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState};
  problem.allSymbols = {badState};
  problem.bootstrapStateAssignments = {{badState, false}};

  std::vector<size_t> noiseStates;
  noiseStates.reserve(noiseStateCount);
  for (size_t index = 0; index < noiseStateCount; ++index) {
    const size_t symbol = firstNoiseState + index;
    noiseStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, index == 1});
  }
  problem.state0Symbols.push_back(guardState);
  problem.allSymbols.push_back(guardState);
  problem.bootstrapStateAssignments.push_back({guardState, false});
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  if (noiseStates.size() >= 2) {
    problem.complementedStatePairs0.push_back(
        {noiseStates[0], noiseStates[1]});
  }

  BoolExpr* unreachableNoiseCone = BoolExpr::createFalse();
  if (noiseStates.size() >= 2) {
    unreachableNoiseCone =
        BoolExpr::And(BoolExpr::Var(noiseStates[0]), BoolExpr::Var(noiseStates[1]));
    for (size_t index = 2; index < noiseStates.size(); ++index) {
      unreachableNoiseCone =
          BoolExpr::And(unreachableNoiseCone, BoolExpr::Var(noiseStates[index]));
    }
  }

  // guardState has a high symbol number and would be outside a simple
  // first-1024 slice.  The noise cone keeps the support huge but is impossible
  // under same-design complement semantics, so proving guardState=0 is the
  // useful local auxiliary fact.
  problem.transitions0 = {
      {badState, BoolExpr::Or(BoolExpr::Var(guardState), unreachableNoiseCone)},
      {guardState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigLargeLocalAuxiliaryInvariantProblemForTest(
    size_t supportNoiseCount,
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t guardState = 3;
  constexpr size_t firstNoiseState = 4;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, guardState};
  problem.allSymbols = {badState, guardState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {guardState, false}};

  std::vector<size_t> noiseStates;
  noiseStates.reserve(supportNoiseCount);
  for (size_t index = 0; index < supportNoiseCount; ++index) {
    const size_t symbol = firstNoiseState + index;
    noiseStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  const size_t firstPaddingState = firstNoiseState + supportNoiseCount;
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  BoolExpr* unreachableNoiseCone = BoolExpr::createFalse();
  if (noiseStates.size() >= 2) {
    problem.complementedStatePairs0.push_back(
        {noiseStates[0], noiseStates[1]});
    unreachableNoiseCone =
        BoolExpr::And(BoolExpr::Var(noiseStates[0]), BoolExpr::Var(noiseStates[1]));
    for (size_t index = 2; index < noiseStates.size(); ++index) {
      unreachableNoiseCone =
          BoolExpr::And(unreachableNoiseCone, BoolExpr::Var(noiseStates[index]));
    }
  }

  // The large support cone forces local auxiliary mining through its bounded
  // candidate selector.  Only guardState has a transition proof; the noise
  // terms keep the support large without needing thousands of useful constants.
  problem.transitions0 = {
      {badState, BoolExpr::Or(BoolExpr::Var(guardState), unreachableNoiseCone)},
      {guardState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigKnownSupportLocalAuxiliaryProblemForTest(
    size_t supportStateCount,
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t guardState = 3;
  constexpr size_t firstSupportState = 4;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, guardState};
  problem.allSymbols = {badState, guardState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {guardState, false}};

  std::vector<size_t> supportStates;
  supportStates.reserve(supportStateCount);
  for (size_t index = 0; index < supportStateCount; ++index) {
    const size_t symbol = firstSupportState + index;
    supportStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  const size_t firstPaddingState = firstSupportState + supportStateCount;
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  BoolExpr* knownFalseSupportCone = makeConjunctionOfVars(supportStates);
  problem.transitions0.emplace_back(
      badState,
      BoolExpr::Or(BoolExpr::Var(guardState), knownFalseSupportCone));
  problem.transitions0.emplace_back(guardState, knownFalseSupportCone);
  for (const size_t symbol : supportStates) {
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }

  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigLocalAuxiliaryRetryLimitProblemForTest(
    size_t supportStateCount,
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t firstSupportState = 3;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState};
  problem.allSymbols = {badState};
  problem.bootstrapStateAssignments = {{badState, false}};

  std::vector<size_t> supportStates;
  supportStates.reserve(supportStateCount);
  for (size_t index = 0; index < supportStateCount; ++index) {
    const size_t symbol = firstSupportState + index;
    supportStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }
  const size_t firstPaddingState = firstSupportState + supportStateCount;
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
  }

  BoolExpr* supportCanMakeBad = BoolExpr::createFalse();
  for (const size_t symbol : supportStates) {
    supportCanMakeBad =
        BoolExpr::Or(supportCanMakeBad, BoolExpr::Var(symbol));
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }
  problem.transitions0.emplace_back(
      badState, BoolExpr::simplify(supportCanMakeBad));

  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

KInductionProblem buildCraigLargeProjectionAuxiliarySuppressionProblemForTest(
    size_t paddingStateCount) {
  constexpr size_t badState = 2;
  constexpr size_t guardState = 3;
  constexpr size_t firstPaddingState = 4;

  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  problem.state0Symbols = {badState, guardState};
  problem.allSymbols = {badState, guardState};
  problem.bootstrapStateAssignments = {
      {badState, false},
      {guardState, false}};
  for (size_t index = 0; index < paddingStateCount; ++index) {
    const size_t symbol = firstPaddingState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
  }

  // Keep the useful proof tiny while the tracked projection itself is large.
  // The stable guard still creates a non-empty auxiliary set, while the
  // trivially safe property lets the test focus on query-clause suppression
  // instead of depending on auxiliaries for the proof.
  problem.transitions0 = {
      {badState, BoolExpr::Var(guardState)},
      {guardState, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::createFalse();
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();
  return problem;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcAuxiliaryConstantsRequireTransitionProof) {
  const KInductionProblem problem = buildCraigAuxiliaryConstantProblemForTest();

  const ScopedEnvVar enableAux("KEPLER_SEC_IMC_AUX_INVARIANTS", "1");
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(problem);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Reset/bootstrap constants are not trusted blindly. Only stableState is
  // kept because its transition proves the same value; unstableState can follow
  // an unconstrained input and must not become an auxiliary invariant.
  EXPECT_NE(
      stderrOutput.find("imc Craig auxiliary constants=1 candidates=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcAuxiliaryEqualitiesStayWithinOneDesign) {
  const KInductionProblem problem =
      buildCraigCrossDesignAuxiliaryEqualityProblemForTest();
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The two states have the same reset value and next expression, but they are
  // in different designs. Craig IMC must not promote that into a relation.
  EXPECT_NE(
      stderrOutput.find("imc Craig auxiliary constants=0 candidates=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("equalities=0 equality_candidates=0"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcPromotesTransitionProvenSameDesignEqualities) {
  const KInductionProblem problem = buildCraigAuxiliaryEqualityProblemForTest();
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // lhsState and rhsState are not constants, but their equality is inductive.
  // unrelatedState shares the reset value but not the next function.
  EXPECT_NE(
      stderrOutput.find("imc Craig auxiliary constants=0 candidates=3"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("equalities=1 equality_candidates=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcOptionsPromoteAuxiliaryConstantsWithoutEnv) {
  const KInductionProblem problem = buildCraigAuxiliaryConstantProblemForTest();
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Large dual-rail IMC uses this option instead of relying on a process-wide
  // env var. The constant still has to be transition-preserved before use.
  EXPECT_NE(
      stderrOutput.find("imc Craig auxiliary constants=1 candidates=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSubstitutesAuxiliaryConstantsBeforeTransitionEncoding) {
  const KInductionProblem problem =
      buildCraigAuxiliaryConstantGatedConeProblemForTest(
          /*coneStateCount=*/4096);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The stable guard is a proven auxiliary constant.  Encode it as a fixed
  // transition leaf so the large gated cone never enters the Craig proof.
  EXPECT_NE(
      stderrOutput.find("imc Craig auxiliary constants=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("transition_states=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_FALSE(result.auxiliaryStateInvariants.empty());
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSubstitutesInactiveResetBeforeTransitionEncoding) {
  const KInductionProblem problem =
      buildCraigResetGatedConeProblemForTest(/*coneStateCount=*/4096);
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Reset is already asserted inactive in every post-bootstrap transition
  // query. Substitute that value before Tseitin encoding so reset-gated support
  // cones do not enter the Craig proof trace.
  EXPECT_NE(
      stderrOutput.find("transition_states=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSkipsAuxiliaryInvariantMiningForHugeBootstrap) {
  const KInductionProblem problem =
      buildCraigAuxiliaryCandidateGuardProblemForTest(10001);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  (void)checker.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Auxiliary constants are only a pruning aid.  Very large bootstrap maps
  // must not spend memory mining transition support before Craig IMC starts.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10001"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig auxiliary constants="),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesLocalAuxiliaryConstantsAfterGlobalMiningSkip) {
  const KInductionProblem problem =
      buildCraigLocalAuxiliaryInvariantProblemForTest(10001);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The global pass must still avoid the huge bootstrap map, but a SAT witness
  // over the tiny projected support can mine transition-proven constants
  // locally and retry the same strict Craig query.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10003"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig local auxiliary constants=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesLocalAuxiliaryEqualitiesAfterGlobalMiningSkip) {
  const KInductionProblem problem =
      buildCraigLocalAuxiliaryEqualityProblemForTest(10000);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The local pass should reuse the same same-design equality proof as the
  // global auxiliary path, but only over the selected Craig support.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10003"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig local auxiliary constants=0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("equalities=1 equality_candidates=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcClosesLocalAuxiliaryConstantsOverComplementRails) {
  const KInductionProblem problem =
      buildCraigComplementLocalAuxiliaryProblemForTest(10000);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Same-design complement rails are already part of the Craig state
  // semantics.  Local auxiliary mining should close constants over those pairs
  // so support that only contains QN can still use a proven Q constant.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10003"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=3 candidates=3"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcPrioritizesSelfPreservingLocalAuxiliaryCandidates) {
  const KInductionProblem problem =
      buildCraigSelfPreservingLocalAuxiliaryPriorityProblemForTest(
          /*noiseStateCount=*/8193,
          /*paddingStateCount=*/2000);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The stable guard is above the first 1024 symbols in a huge support pool.
  // Candidate scoring should promote cheaply self-preserving constants before
  // fan-in-only noise, then the normal transition proof validates the choice.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10195"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=1 candidates=8195 "
          "selected=1025 candidate_limit=1024"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSelectsLocalAuxiliaryConstantsFromLargeSupport) {
  const KInductionProblem problem =
      buildCraigLargeLocalAuxiliaryInvariantProblemForTest(
          /*supportNoiseCount=*/4097,
          /*paddingStateCount=*/6000);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Local auxiliary mining must not give up when the current projection support
  // is above the candidate budget. It should select a bounded slice, prove the
  // stable guard constant, and retry before growing the projection.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10099"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=1 candidates=4099 "
          "selected=4096"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcShrinksLocalAuxiliarySliceForHugeSupport) {
  const KInductionProblem problem =
      buildCraigLargeLocalAuxiliaryInvariantProblemForTest(
          /*supportNoiseCount=*/8193,
          /*paddingStateCount=*/2000);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Huge local support pools are sorted by transition fanin score and then
  // capped before the transition-proof pass.  The useful guard is still in the
  // selected slice, but IMC avoids thousands of low-value SAT checks.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10195"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=1 candidates=8195 "
          "selected=1024 candidate_limit=1024"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcProvesLocalAuxiliaryConstantsFromKnownSupport) {
  const KInductionProblem problem =
      buildCraigKnownSupportLocalAuxiliaryProblemForTest(
          /*supportStateCount=*/300,
          /*paddingStateCount=*/9800);
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The guard's next-state support is larger than the SAT proof support limit,
  // but every support bit is already a local candidate constant.  IMC should
  // prove the whole local set by evaluating that known support instead of
  // expanding the projection.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10102"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=302 candidates=302 "
          "selected=302"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesSecondLocalAuxiliaryRetryBeforeProjection) {
  const KInductionProblem problem =
      buildCraigLocalAuxiliaryRetryLimitProblemForTest(
          /*supportStateCount=*/4097,
          /*paddingStateCount=*/6000);
  const std::unordered_set<size_t> initialTrackedStates = {2};
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.maxProjectionStates = 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The first bounded local-aux slice is useful but leaves two support bits
  // unconstrained.  A second bounded slice should prove the remaining local
  // constants before IMC grows the Craig projection.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips auxiliary invariants candidates=10098"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=4096 candidates=4098 "
          "selected=4096"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig local auxiliary constants=2 candidates=2 "
          "selected=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig local auxiliary retry limit reached"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig refines transition projection states=1->"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesDirectCadicalProfileForLargeProjectionQueries) {
  const KInductionProblem problem =
      buildCraigLargeProjectionAuxiliarySuppressionProblemForTest(
          /*paddingStateCount=*/6200);
  const std::unordered_set<size_t> initialTrackedStates(
      problem.state0Symbols.begin(), problem.state0Symbols.end());
  CraigImcOptions options;
  options.enableAuxiliaryInvariants = true;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // High-projection image queries keep the strict Craig formula, but must avoid
  // CaDiCaL variable elimination because Craig tracing records every derived
  // resolvent. The direct profile keeps that optimization local to IMC.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig uses direct CaDiCaL profile phase=image "
          "tracked_states=6202"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcOptionsUseDirectConcreteCubeSourceWithoutEnv) {
  const KInductionProblem problem = buildCraigAuxiliaryConstantProblemForTest();
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Large dual-rail IMC turns this on through options so the exact bootstrap
  // cube does not need to be synthesized as another Craig source region.
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("direct_cube_source=1"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcCarriesModerateHelperAuxiliarySeed) {
  constexpr size_t firstState = 2;
  constexpr size_t stateCount = 600;
  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  for (size_t index = 0; index < stateCount; ++index) {
    const size_t symbol = firstState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }
  problem.bad = BoolExpr::Var(firstState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();

  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  for (const size_t symbol : problem.state0Symbols) {
    options.helperAuxiliaryStateInvariants.push_back({symbol, false});
  }
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // BP's retained-helper tail carries roughly 3K transition-proven facts.
  // Keep moderate helper packets available so later singleton outputs do not
  // rebuild the same auxiliary pruning from scratch.
  EXPECT_NE(
      stderrOutput.find("imc Craig seeds helper auxiliary invariants"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig skips broad helper auxiliary invariants"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSkipsBroadHelperAuxiliarySeed) {
  constexpr size_t firstState = 2;
  constexpr size_t stateCount = 5000;
  KInductionProblem problem;
  problem.resetBootstrapCycles = 1;
  for (size_t index = 0; index < stateCount; ++index) {
    const size_t symbol = firstState + index;
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.bootstrapStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }
  problem.bad = BoolExpr::Var(firstState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.totalStateCount = problem.state0Symbols.size();

  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  for (const size_t symbol : problem.state0Symbols) {
    options.helperAuxiliaryStateInvariants.push_back({symbol, false});
  }
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      /*initialTrackedStates=*/nullptr,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Very broad helper auxiliary packets are not a compact proof hint anymore;
  // they become a side condition on every image query.  Skip them and let
  // strict IMC rediscover only the local facts it actually needs.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips broad helper auxiliary invariants "
          "constants=5000 equalities=0 limit=4096"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig seeds helper auxiliary invariants"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcAdvancesFocusedLookaheadAfterSaturatedQBudget) {
  CraigImcGrowthBudget budget;
  budget.maxInterpolantClauses = 100000;
  budget.maxInterpolantLiterals = 250000;
  budget.maxInterpolantAuxiliaries = 50000;

  // The saturated focused q-pass limit is only a proof-size guard.  Strict IMC
  // can still try the next unroll depth from S0 instead of reporting the
  // singleton inconclusive or attempting the known-explosive next q pass.
  EXPECT_TRUE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/12,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/82359,
      /*interpolantLiterals=*/192171,
      /*interpolantAuxiliaries=*/27453));
  EXPECT_TRUE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/7,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/214323,
      /*interpolantLiterals=*/500087,
      /*interpolantAuxiliaries=*/71441));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/true,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/12,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/82359,
      /*interpolantLiterals=*/192171,
      /*interpolantAuxiliaries=*/27453));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/5,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/13443,
      /*interpolantLiterals=*/31367,
      /*interpolantAuxiliaries=*/4481));
  EXPECT_TRUE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/3,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/2541,
      /*interpolantLiterals=*/5929,
      /*interpolantAuxiliaries=*/847,
      /*qExpansionPassLimit=*/3));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/3,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/2541,
      /*interpolantLiterals=*/5929,
      /*interpolantAuxiliaries=*/847,
      /*qExpansionPassLimit=*/6));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"clauses",
      /*qExpansionPass=*/12,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/82359,
      /*interpolantLiterals=*/192171,
      /*interpolantAuxiliaries=*/27453));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/5,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/82359,
      /*interpolantLiterals=*/192171,
      /*interpolantAuxiliaries=*/27453));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/12,
      /*lookahead=*/32,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/82359,
      /*interpolantLiterals=*/192171,
      /*interpolantAuxiliaries=*/27453));
  EXPECT_TRUE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/12,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/567639,
      /*interpolantLiterals=*/1324491,
      /*interpolantAuxiliaries=*/189213));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterSaturatedFocusedQBudget(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*qExpansionPass=*/12,
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget,
      /*interpolantClauses=*/900000,
      /*interpolantLiterals=*/1900000,
      /*interpolantAuxiliaries=*/260000));
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcAdvancesFocusedLookaheadAfterBudgetedSatFrontier) {
  CraigImcGrowthBudget budget;
  budget.maxQExpansionPass = 4;

  // BP's retained singleton tail reached a fully tracked focused SAT frontier
  // at lookahead 3/q7.  That is strict IMC's cue to try k=4, not a reason to
  // stop merely because the q-pass growth guard had already fired.
  EXPECT_TRUE(shouldAdvanceCraigLookaheadAfterBudgetedFocusedSat(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterBudgetedFocusedSat(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/true,
      /*budgetReason=*/"q_pass",
      /*lookahead=*/3,
      /*maxLookahead=*/32,
      budget));
  EXPECT_FALSE(shouldAdvanceCraigLookaheadAfterBudgetedFocusedSat(
      /*focusedTransitionProjection=*/true,
      /*hasUntrackedTransitionSupport=*/false,
      /*budgetReason=*/"q_pass",
      /*lookahead=*/32,
      /*maxLookahead=*/32,
      budget));
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcBulkImportsModestFocusedProjectionSupport) {
  // BP's early single-output churn reached a focused 36K transition cone and
  // was paying one saturated Craig rebuild per 4K imported states.  Import that
  // modest focused support in one strict refinement step.
  EXPECT_EQ(
      craigBoundedProjectionRefinementLimit(
          /*candidateCount=*/26232,
          /*transitionSupportSize=*/36088,
          /*focusedTransitionProjection=*/true),
      26232u);
  EXPECT_EQ(
      craigBoundedProjectionRefinementLimit(
          /*candidateCount=*/21562,
          /*transitionSupportSize=*/36088,
          /*focusedTransitionProjection=*/true),
      21562u);

  // Larger focused pools still use the bounded stride that protects the
  // memory-heavy BP tail.
  EXPECT_EQ(
      craigBoundedProjectionRefinementLimit(
          /*candidateCount=*/32769,
          /*transitionSupportSize=*/36088,
          /*focusedTransitionProjection=*/true),
      4096u);
  EXPECT_EQ(
      craigBoundedProjectionRefinementLimit(
          /*candidateCount=*/80046,
          /*transitionSupportSize=*/117866,
          /*focusedTransitionProjection=*/true),
      512u);
  EXPECT_EQ(
      craigBoundedProjectionRefinementLimit(
          /*candidateCount=*/96,
          /*transitionSupportSize=*/36088,
          /*focusedTransitionProjection=*/false),
      64u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcSkipsLocalAuxiliaryMiningForLargeRetainedHelperTail) {
  // Helper-backed singleton outputs still need their small local-auxiliary
  // packets; those transition-proven facts closed BP's first hard singleton
  // before the projection grew into the broad retained-helper tail.
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/false,
      /*trackedStateCount=*/448,
      /*transitionSupportSize=*/736,
      /*helperInvariantRegionCount=*/3));
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/1878,
      /*transitionSupportSize=*/10640,
      /*helperInvariantRegionCount=*/3));

  EXPECT_TRUE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/42584,
      /*transitionSupportSize=*/84516,
      /*helperInvariantRegionCount=*/6));

  // Once helper auxiliaries prune BP's tail to 49K support, the existing
  // bounded local-auxiliary pass is cheaper than another deep lookahead walk.
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/49024,
      /*transitionSupportSize=*/49024,
      /*helperInvariantRegionCount=*/6));
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/false,
      /*trackedStateCount=*/36088,
      /*transitionSupportSize=*/36644,
      /*helperInvariantRegionCount=*/6));
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/36088,
      /*transitionSupportSize=*/36644,
      /*helperInvariantRegionCount=*/3));
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/9856,
      /*transitionSupportSize=*/36088,
      /*helperInvariantRegionCount=*/6));
  EXPECT_FALSE(shouldSkipCraigLocalAuxiliaryMiningForLargeRetainedHelper(
      /*focusedTransitionProjection=*/true,
      /*trackedStateCount=*/36088,
      /*transitionSupportSize=*/9856,
      /*helperInvariantRegionCount=*/0));
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcShortensSaturatedQReplayForLargeRetainedHelperTail) {
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      3u);

  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/49024,
          /*transitionSupportSize=*/49024,
          /*helperInvariantRegionCount=*/6),
      3u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/49682,
          /*transitionSupportSize=*/49682,
          /*helperInvariantRegionCount=*/3),
      6u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/39728,
          /*transitionSupportSize=*/39728,
          /*helperInvariantRegionCount=*/3),
      6u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/3),
      6u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/85498,
          /*transitionSupportSize=*/85498,
          /*helperInvariantRegionCount=*/3),
      6u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/9856,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      6u);
  EXPECT_EQ(
      craigFocusedSaturatedQExpansionPassLimit(
          /*focusedTransitionProjection=*/false,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      6u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcRefinesLargeRetainedHelperTailProjectionAfterQ3) {
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      3u);

  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/49024,
          /*transitionSupportSize=*/49024,
          /*helperInvariantRegionCount=*/6),
      3u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/49682,
          /*transitionSupportSize=*/49682,
          /*helperInvariantRegionCount=*/3),
      0u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/39728,
          /*transitionSupportSize=*/84336,
          /*helperInvariantRegionCount=*/3),
      0u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/3),
      0u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/82450,
          /*transitionSupportSize=*/85498,
          /*helperInvariantRegionCount=*/3),
      0u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/true,
          /*trackedStateCount=*/9856,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      0u);
  EXPECT_EQ(
      craigFocusedProjectionRefinementQExpansionPassLimit(
          /*focusedTransitionProjection=*/false,
          /*trackedStateCount=*/42584,
          /*transitionSupportSize=*/84516,
          /*helperInvariantRegionCount=*/6),
      0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcCapsExplosiveFocusedImageRequestExpansion) {
  // BP's lookahead-4 tail expanded from a useful 9,336-state suffix request to
  // a 37,984-state transition request and 130K local leaves.  Keep that query
  // as a weaker strict over-approximation instead of materializing the spike.
  EXPECT_FALSE(shouldCapCraigFocusedImageTransitionRequests(
      /*expandedRequestCount=*/9336));
  EXPECT_TRUE(shouldCapCraigFocusedImageTransitionRequests(
      /*expandedRequestCount=*/37984));
  EXPECT_EQ(
      cappedCraigFocusedImageTransitionRequestCount(
          /*currentRequestCount=*/9336,
          /*expandedRequestCount=*/37984),
      12000u);
  EXPECT_EQ(
      craigFocusedImageTransitionRequestLimit(
          /*trackedStateCount=*/49024,
          /*helperInvariantRegionCount=*/6),
      8192u);
  EXPECT_EQ(
      craigFocusedImageTransitionRequestLimit(
          /*trackedStateCount=*/36088,
          /*helperInvariantRegionCount=*/6),
      12000u);
  EXPECT_EQ(
      craigFocusedImageTransitionRequestLimit(
          /*trackedStateCount=*/49024,
          /*helperInvariantRegionCount=*/3),
      10000u);
  EXPECT_EQ(
      craigFocusedImageTransitionRequestLimit(
          /*trackedStateCount=*/58104,
          /*helperInvariantRegionCount=*/9),
      8192u);
  EXPECT_EQ(
      craigFocusedImageTransitionRequestLimit(
          /*trackedStateCount=*/9856,
          /*helperInvariantRegionCount=*/6),
      12000u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcCombinesRetainedSingletonWithReusableHelper) {
  EXPECT_TRUE(shouldCombineCraigHelpersForSmallRawSingleton(
      /*useSmallRawSingletonInvariant=*/true,
      /*reusableInvariantHasRegions=*/true));
  EXPECT_FALSE(shouldCombineCraigHelpersForSmallRawSingleton(
      /*useSmallRawSingletonInvariant=*/false,
      /*reusableInvariantHasRegions=*/true));
  EXPECT_FALSE(shouldCombineCraigHelpersForSmallRawSingleton(
      /*useSmallRawSingletonInvariant=*/true,
      /*reusableInvariantHasRegions=*/false));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcProjectionBudgetCoversRetainedHelperTail) {
  // BP's retained-helper tail needs the full 84,516-state focused projection
  // surface, but should stay below the broader >90K memory-risk regime.
  EXPECT_GE(largeDualRailCraigImcProjectionStateLimit(), 84516u);
  EXPECT_LT(largeDualRailCraigImcProjectionStateLimit(), 90000u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcUsesProofDerivedCraigInterpolation) {
  const KInductionProblem problem = buildCraigResetSecProblem(true);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(4);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("imc Craig projection round="), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcStartupProbeUsesRawSupportSizing) {
  const KInductionProblem problem = buildCraigResetSecProblem(true);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  (void)engine.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Startup witness probes are concrete bounded SAT checks.  Their ordering
  // should not spend a full Craig projection-closure walk before the first
  // proof attempt; RISC-V-sized output sets were dominated by that sizing pass.
  EXPECT_NE(
      stderrOutput.find("imc large dual-rail bounded witness probes="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("projection_sizing=raw_support"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcBatchesWideSharedOutputCones) {
  const KInductionProblem problem = buildWideSharedConeImcProblem(3);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Each output individually exceeds the old 128-symbol IMC Craig support
  // limit.  Since the support is almost identical, one classic IMC query over
  // the three-output conjunction avoids rebuilding the same wide cone per bit.
  EXPECT_NE(
      stderrOutput.find("imc Craig output batch first=0 end=3"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(result.status, IMCStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcPreSplitsDisjointWideOutputCones) {
  const KInductionProblem problem = buildDisjointWideConeImcBatchProblem();
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});

  // The two outputs are adjacent but share no support. IMC must split them
  // before SAT instead of spending minutes learning that the combined Craig
  // proof is too broad.
  ASSERT_EQ(batches.size(), 2u);
  EXPECT_EQ(batches[0], std::make_pair(size_t{0}, size_t{1}));
  EXPECT_EQ(batches[1], std::make_pair(size_t{1}, size_t{2}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcBatchesOutputsWithSharedProjectionSurface) {
  const KInductionProblem problem = buildProjectionSharedImcBatchProblem();
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});

  // Raw output support alone would split these outputs because the bad
  // predicates touch different output registers. Craig IMC pays for the
  // transition projection, though, and both outputs expand to the same
  // same-design state surface. Batch them so future AES-like cases do not
  // rediscover that projection one bit at a time.
  ASSERT_EQ(batches.size(), 1u);
  EXPECT_EQ(batches[0], std::make_pair(size_t{0}, size_t{2}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcAdaptsBatchSizeForHugeProjectionSurface) {
  const KInductionProblem problem = buildProjectionSharedImcBatchProblem(
      /*sharedTransitionStates=*/2050,
      /*outputCount=*/3);
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});

  // Each output has tiny raw support, but its Craig projection pulls a wide
  // same-design transition surface. Keep the batch small before the first
  // interpolating SAT query creates a wide OR'ed bad predicate.
  ASSERT_EQ(batches.size(), 2u);
  EXPECT_EQ(batches[0], std::make_pair(size_t{0}, size_t{2}));
  EXPECT_EQ(batches[1], std::make_pair(size_t{2}, size_t{3}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcSkipsProjectionCacheForHugeOutputStateProduct) {
  constexpr size_t kSharedTransitionStates = 1000;
  constexpr size_t kOutputCount = 400;
  const KInductionProblem problem = buildProjectionSharedImcBatchProblem(
      kSharedTransitionStates,
      kOutputCount);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // BP-like dual-rail problems have many outputs over a huge state surface.
  // Avoid materializing one transition-closed projection per output before
  // the first Craig query; raw support batching keeps the cache bounded.
  EXPECT_NE(
      stderrOutput.find("imc Craig skips projection support cache"),
      std::string::npos)
      << stderrOutput;
  ASSERT_EQ(batches.size(), kOutputCount);
  EXPECT_EQ(batches.front(), std::make_pair(size_t{0}, size_t{1}));
  EXPECT_EQ(
      batches.back(),
      std::make_pair(kOutputCount - 1, kOutputCount));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcSkipsProjectionCacheForDenseRiscvSurface) {
  constexpr size_t kSharedTransitionStates = 4096;
  constexpr size_t kOutputCount = 65;
  const KInductionProblem problem = buildProjectionSharedImcBatchProblem(
      kSharedTransitionStates,
      kOutputCount);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // sky130*_riscv32i has 4K+ dual-rail state bits and a 99-output bus
  // surface.  That sits below the old product cap but still spends minutes
  // computing transition closures before Craig IMC starts.
  EXPECT_NE(
      stderrOutput.find("imc Craig skips projection support cache"),
      std::string::npos)
      << stderrOutput;
  ASSERT_EQ(batches.size(), kOutputCount);
  EXPECT_EQ(batches.front(), std::make_pair(size_t{0}, size_t{1}));
  EXPECT_EQ(
      batches.back(),
      std::make_pair(kOutputCount - 1, kOutputCount));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcBudgetSplitPreservesLaterProvedOutput) {
  KInductionProblem problem = buildCraigResetSecProblem(/*equivalent=*/true);
  problem.observedOutputNames = {"out0", "out1"};
  problem.observedOutputExprs0.push_back(problem.observedOutputExprs0.front());
  problem.observedOutputExprs1.push_back(problem.observedOutputExprs0.front());
  // The first output exhausts the strict Craig budget. The second is a
  // tautology, so recursive splitting must retain its independent proof.
  problem.property = BoolExpr::And(
      makeEqualityExpr(
          problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]),
      makeEqualityExpr(
          problem.observedOutputExprs0[1], problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  const ScopedEnvVar maxQPass("KEPLER_SEC_IMC_CRAIG_MAX_Q_PASS", "1");

  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The scheduled parent may seed the shared sibling surface, but after a
  // budget split each child must restart from only its own output range.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=0 end=2 first_name=out0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig splitting output batch after growth budget first=0 end=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=0 end=1 first_name=out0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=1 end=2 first_name=out1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig stopping after inconclusive output batch first=0 end=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, IMCStatus::Inconclusive);
  ASSERT_EQ(result.coveredOutputs.size(), 2u);
  EXPECT_FALSE(result.coveredOutputs[0]);
  EXPECT_TRUE(result.coveredOutputs[1]);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesModelGuidedBootstrapProjectionRefinement) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildBootstrapModelGuidedCraigProjectionProblem();
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The first projected SAT model leaves only a small near-saturated remainder,
  // so Craig IMC imports that full remainder instead of spending another
  // bounded refinement pass on the same support.
  EXPECT_NE(
      stderrOutput.find("imc Craig projection round=0 states=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig imports near-saturated projection remainder "
          "selected=96 tracked_states=1 full=97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig model-guided projection refinement "
          "candidates=96 selected=64 full=97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig refines transition projection states=1->97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(result.status, CraigImcStatus::CounterexampleCandidate);
  EXPECT_NE(result.status, CraigImcStatus::BudgetExceeded);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcKeepsModelGuidedRefinementSemanticallyMinimal) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildBootstrapModelGuidedCraigProjectionProblem(
          /*supportCount=*/96,
          /*assignSupportBootstrap=*/true,
          /*addDualRailPartners=*/true);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Missing dual-rail partners make the projected query an over-approximation,
  // so proof soundness is preserved.  The near-saturated import pulls the whole
  // remaining transition surface, including partners, in one pass.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig imports near-saturated projection remainder "
          "selected=192 tracked_states=1 full=193"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig model-guided projection refinement "
          "candidates=96 selected=64 full=193"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig refines transition projection states=1->193"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(result.status, CraigImcStatus::CounterexampleCandidate);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcBoundsLargeProjectionRefinementWithoutModelHint) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildBootstrapModelGuidedCraigProjectionProblem(
          /*supportCount=*/96,
          /*assignSupportBootstrap=*/false);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // When the SAT model does not contradict reset-known support states, Craig
  // still recognizes the small near-saturated remainder and imports it in one
  // pass instead of iterating a bounded 64-state slice.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig imports near-saturated projection remainder "
          "selected=96 tracked_states=1 full=97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement "
          "candidates=96 selected=64 full=97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig refines transition projection states=1->97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(result.status, CraigImcStatus::CounterexampleCandidate);
  EXPECT_NE(result.status, CraigImcStatus::BudgetExceeded);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcScoresBoundedProjectionRefinementByFanin) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest();
  std::unordered_set<size_t> initialTrackedStates = {2, 3, 4, 5, 6};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = 600;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // When model-guided reset facts are unavailable, prioritize support states
  // that feed many tracked next-state functions.  This keeps high-fan-in
  // control symbols ahead of low-id decoy support.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=97"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=5"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcWidensBoundedProjectionRefinementForHugeSupport) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest(
          /*helperTrackedCount=*/4,
          /*decoySupportCount=*/8200);
  std::unordered_set<size_t> initialTrackedStates = {2, 3, 4, 5, 6};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = initialTrackedStates.size() + 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // BP-like support pools should move by a wider scored slice than the small
  // 64-symbol default, while still ranking the high-fan-in control first.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=8201 "
          "selected=512"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=5"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcWidensHighSupportRefinementWhileScoresAreStrong) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest(
          /*helperTrackedCount=*/100,
          /*decoySupportCount=*/84000);
  std::unordered_set<size_t> initialTrackedStates = {2};
  for (size_t symbol = 3; symbol < 103; ++symbol) {
    initialTrackedStates.insert(symbol);
  }
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = initialTrackedStates.size() + 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The partial focused image cap leaves BP's hard tail around 84K support.
  // While the fan-in score is still strong, use the wider strict slice instead
  // of rebuilding the same capped proof one 256-state step at a time.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=83998 "
          "selected=4096"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=101"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcUsesWideStrideForHighSupportLowScoreRefinement) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest(
          /*helperTrackedCount=*/4,
          /*decoySupportCount=*/84000);
  std::unordered_set<size_t> initialTrackedStates = {2, 3, 4, 5, 6};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = initialTrackedStates.size() + 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // BP's partial-cap tail enters a flat-score surface near 84K support.  Move
  // by the focused strict slice there; the >100K test below keeps the tighter
  // cap for truly huge low-score cones.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=84001 "
          "selected=4096"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=5"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcWidensVeryHighSupportRefinementWhileScoresAreStrong) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest(
          /*helperTrackedCount=*/100,
          /*decoySupportCount=*/100000);
  std::unordered_set<size_t> initialTrackedStates = {2};
  for (size_t symbol = 3; symbol < 103; ++symbol) {
    initialTrackedStates.insert(symbol);
  }
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = initialTrackedStates.size() + 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Very large BP tails should still move quickly while the fan-in scorer has a
  // strong signal.  The low-score plateau test below keeps the later cap.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=99998 "
          "selected=1024"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("top_score=101"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcFreezesAndCapsLowScoreFaninRefinementForHugeSupport) {
  const KInductionProblem problem =
      buildHighFaninCraigProjectionProblemForTest(
          /*helperTrackedCount=*/4,
          /*decoySupportCount=*/100000);
  std::unordered_set<size_t> initialTrackedStates = {2, 3, 4, 5, 6};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = initialTrackedStates.size() + 1;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Once a BP-sized support pool has only low fan-in scores left, do not keep
  // materializing enormous resolver support sets just to refresh the ranking.
  const std::string freezeDiag =
      "imc Craig freezes low-score fanin scoring "
      "candidates=100001 top_score=5 support=100006";
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig skips local auxiliary invariants support=100006 "
          "support_limit=65536"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig weakens projected local state semantics leaves=100006 "
          "leaf_limit=100000"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find(freezeDiag), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      KEPLER_FORMAL::SEC::detail::countTextOccurrences(
          stderrOutput, freezeDiag),
      1u)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig caps low-score bounded refinement "
          "candidates=100001 selected_limit=128 top_score=5 "
          "support=100006 score_limit=64"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig bounded projection refinement candidates=100001 "
          "selected=128 full=100006 top_score=5"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcBackfillsTinyModelGuidedRefinementForLargeSupport) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildTinyModelGuidedBackfillCraigProjectionProblemForTest(
          /*decoyPairCount=*/4100);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // A large support cone with a one-bit SAT witness should not spend one Craig
  // rebuild per model-guided bit.  Backfill the tiny witness with a bounded
  // scored slice in the same strict IMC refinement step.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig model-guided projection refinement candidates=1 "
          "selected=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig bounded projection refinement candidates="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("selected=512"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcBackfillsMediumModelGuidedRefinementForLargeSupport) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildTinyModelGuidedBackfillCraigProjectionProblemForTest(
          /*decoyPairCount=*/4100,
          /*controlCount=*/128);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  (void)checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // On large supports the model-guided slice can be much larger than 64 and
  // still smaller than the adaptive 512-symbol stride.  Backfill those medium
  // witnesses too, so BP-sized cones do not spend one rebuild per model slice.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig model-guided projection refinement candidates=128 "
          "selected=128"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig bounded projection refinement candidates="),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcStopsProjectionRefinementAtGrowthBudget) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildBootstrapModelGuidedCraigProjectionProblem(
          /*supportCount=*/96,
          /*assignSupportBootstrap=*/false);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxProjectionStates = 32;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // A single hard output cannot be bisected further. The transition build can
  // complete, but the projection-state guard still reports the strict growth
  // budget before importing an oversized refinement slice.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig growth budget exceeded reason=projection_states"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find(" state_limit=32"), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::BudgetExceeded);
}

TEST_F(SequentialEquivalenceStrategyTests,
       CraigImcStopsOversizedImageBeforeCraigBuild) {
  constexpr size_t outputState = 2;
  const KInductionProblem problem =
      buildBootstrapModelGuidedCraigProjectionProblem(
          /*supportCount=*/96,
          /*assignSupportBootstrap=*/false);
  const std::unordered_set<size_t> initialTrackedStates = {outputState};
  CraigImcOptions options;
  options.enableDirectConcreteCubeSource = true;
  options.growthBudget.enabled = true;
  options.growthBudget.maxImageTransitionStates = 32;
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  CraigInterpolatingModelChecker checker(
      problem,
      /*helperInvariantRegions=*/nullptr,
      &initialTrackedStates,
      options);
  const CraigImcResult result = checker.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The transition planner can see the projected image surface before the
  // Craig solver is allocated.  Trip the strict growth budget there instead of
  // materializing a proof trace that the caller will discard as inconclusive.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig growth budget exceeded reason=transition_build"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find(" transition_support=97"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find(" support_limit=32"), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("imc Craig image build begin"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, CraigImcStatus::BudgetExceeded);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcBudgetRetrySingleOutputWithSelfProjection) {
  const KInductionProblem problem = buildProjectionSharedImcBatchProblem(
      /*sharedTransitionStates=*/1100,
      /*outputCount=*/1);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  const ScopedEnvVar maxQPass("KEPLER_SEC_IMC_CRAIG_MAX_Q_PASS", "1");

  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // AES-like single-output slices can have tiny bad support but a huge
  // precomputed transition seed. After the first seeded Craig attempt exceeds
  // budget, retry strict IMC from the property's own support instead of
  // spending the rest of the run on the same oversized seed.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=0 end=1 "
          "first_name=projection_shared_out0 bad_support=1 "
          "tracked_seed_states=1102"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig retrying single output with self projection first=0 "
          "end=1 dropped_seed_states=1102"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig projection round=0 states=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(result.status, IMCStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcPreSplitsHugeSharedOutputCones) {
  const KInductionProblem problem =
      buildWideSharedConeImcProblem(/*outputCount=*/2,
                                    /*sharedSupportCount=*/1100);
  const auto batches = buildLargeDualRailCraigImcOutputBatches(
      problem, OutputBatchingLimits{/*maxOutputBatchSize=*/8,
                                    /*outputBatchSupportLimit=*/8192});

  // Huge shared cones look batch-friendly by overlap alone, but the combined
  // bad predicate creates much larger Craig interpolants. Keep them single.
  ASSERT_EQ(batches.size(), 2u);
  EXPECT_EQ(batches[0], std::make_pair(size_t{0}, size_t{1}));
  EXPECT_EQ(batches[1], std::make_pair(size_t{1}, size_t{2}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcReusesCraigInvariantAcrossWideBatches) {
  const KInductionProblem problem = buildWideSharedConeImcProblem(9);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The first eight outputs reach the McMillan fixed point with one Craig
  // step. Later outputs have the same reachable-state surface, so IMC can
  // reuse the saved region against the new bad predicate.
  EXPECT_NE(
      stderrOutput.find("imc Craig output batch first=0 end=8"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig reused invariant for output batch first=8 end=9"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, IMCStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcReusesSmallCraigInvariantAcrossBatches) {
  const KInductionProblem problem =
      buildWideSharedConeImcProblem(/*outputCount=*/9,
                                    /*sharedSupportCount=*/8);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // AES proves a small control output before the text bus. Keep such Craig
  // invariants available as helpers even when they track far fewer than the
  // wide datapath-state threshold.
  EXPECT_NE(
      stderrOutput.find("imc Craig output batch first=0 end=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig reused invariant for output batch first=1 end=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig reused invariant for output batch first=8 end=9"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, IMCStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LargeDualRailImcSeedsAuxiliaryInvariantsFromReusableHelper) {
  const KInductionProblem problem =
      buildCraigAuxiliaryReuseAcrossOutputsProblemForTest(10001);
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

  testing::internal::CaptureStderr();
  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const IMCResult result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // The saved helper carries transition-proven auxiliary constants into the
  // next strict Craig batch.  This keeps large dual-rail output sweeps from
  // paying the same local-mining cost and proof width repeatedly.
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=0 end=1 first_name=aux_reuse_out0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "imc Craig output batch first=1 end=2 first_name=aux_reuse_out1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("imc Craig seeds helper auxiliary invariants"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(result.status, IMCStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineFindsReachableBadState) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, IMCStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.witness->badFrame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineFindsDelayedBadStateAfterFailedInductionStep) {
  KInductionProblem problem;
  constexpr size_t firstState = 2;
  constexpr size_t delayedBadState = 3;
  problem.state0Symbols = {firstState, delayedBadState};
  problem.allSymbols = {firstState, delayedBadState};
  problem.transitions0 = {
      {firstState, BoolExpr::createTrue()},
      {delayedBadState, BoolExpr::Var(firstState)}};
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(firstState)),
      BoolExpr::Not(BoolExpr::Var(delayedBadState)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 2;
  problem.bad = BoolExpr::Var(delayedBadState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  // IMC now tries the sound induction step before frontier witness search.  If
  // that proof does not close, it must still extend the concrete frontier and
  // report a real delayed counterexample.
  EXPECT_EQ(result.status, IMCStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.bound, 2u);
  EXPECT_EQ(result.witness->badFrame, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineProofOnlyFrontierStillLocalizesReachableBad) {
  KInductionProblem problem;
  constexpr size_t firstState = 2;
  constexpr size_t delayedBadState = 3;
  problem.observedOutputNames = {"stable", "delayed"};
  problem.state0Symbols = {firstState, delayedBadState};
  problem.allSymbols = {firstState, delayedBadState};
  problem.observedOutputExprs0 = {
      BoolExpr::createFalse(), BoolExpr::Var(delayedBadState)};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.transitions0 = {
      {firstState, BoolExpr::createTrue()},
      {delayedBadState, BoolExpr::Var(firstState)}};
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(firstState)),
      BoolExpr::Not(BoolExpr::Var(delayedBadState)));
  problem.initializedStateCount = 2;
  problem.totalStateCount = 13;
  problem.usesDualRailStateEncoding = true;
  // This proof-only budget fixture models binary outputs; supply their rails
  // so witness decoding follows the same contract as extracted dual-rail SEC.
  problem.dualRailObservedOutputs0 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::Var(delayedBadState),
       BoolExpr::Not(BoolExpr::Var(delayedBadState))}};
  problem.dualRailObservedOutputs1 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::createFalse(), BoolExpr::createTrue()}};
  problem.property = BoolExpr::And(
      makeEqualityExpr(
          problem.observedOutputExprs0[0], problem.observedOutputExprs1[0]),
      makeEqualityExpr(
          problem.observedOutputExprs0[1], problem.observedOutputExprs1[1]));
  problem.bad = BoolExpr::Not(problem.property);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  // Once a delayed bad state is reachable, IMC must follow the exact witness
  // path and report the mismatch instead of closing from a proof-only summary.
  EXPECT_EQ(result.status, IMCStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.bound, 2u);
  EXPECT_EQ(result.witness->badFrame, 2u);
  ASSERT_EQ(result.witness->outputMismatches.size(), 1u);
  EXPECT_EQ(result.witness->outputMismatches[0].signal, "delayed");
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineValidatesConcreteBaseWhenInductionCloses) {
  KInductionProblem problem;
  constexpr size_t badState = 2;
  problem.state0Symbols = {badState};
  problem.allSymbols = {badState};
  problem.transitions0 = {{badState, BoolExpr::createTrue()}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(badState));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(badState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = BoolExpr::createTrue();
  problem.inductionBad = BoolExpr::createFalse();

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  // A closed induction step is only a proof once the concrete SEC base horizon
  // is also clean.  This catches accidental "step-only" equivalence results.
  EXPECT_EQ(result.status, IMCStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.witness->badFrame, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineProvesEquivalentExactlyAtThreeFrames) {
  const auto problem = buildLinearChainSecProblem(4);

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  EXPECT_EQ(result.bound, 3u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineBatchesMultiOutputProblemsWithoutFallbackInduction) {
  auto problem = buildLinearChainSecProblem(4);
  problem.observedOutputNames = {"terminal_state", "low_state_bit"};
  problem.observedOutputExprs0.push_back(BoolExpr::Var(problem.state0Symbols.front()));
  problem.observedOutputExprs1.push_back(BoolExpr::Var(problem.state1Symbols.front()));

  BoolExpr* property = BoolExpr::createTrue();
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    property = BoolExpr::And(
        property,
        makeEqualityExpr(problem.observedOutputExprs0[i], problem.observedOutputExprs1[i]));
  }
  problem.property = BoolExpr::simplify(property);
  problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, IMCStatus::Equivalent);
  // Exact IMC should close on the real reachable frontier here. The old
  // fallback-induction shortcut closed one frame earlier, but IMC must not jump
  // into a different proof engine.
  EXPECT_EQ(result.bound, 3u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       IMCEngineRemainsInconclusiveAtFourFramesWhenFiveAreNeeded) {
  const auto problem = buildLinearChainSecProblem(6);

  IMCEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(4);

  EXPECT_EQ(result.status, IMCStatus::Inconclusive);
  EXPECT_EQ(result.bound, 4u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineProvesEquivalentExactlyAtThreeFrames) {
  const auto problem = buildLinearChainSecProblem(4);

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(result.bound, 3u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineRemainsInconclusiveAtFourFramesWhenFiveAreNeeded) {
  const auto problem = buildLinearChainSecProblem(6);

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(4);

  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(result.bound, 4u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       InductionStepSolverUsesExplicitInvariantWhenProvided) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.state1Symbols = {3};
  problem.allSymbols = {2, 3};
  problem.transitions0 = {{2, BoolExpr::Var(2)}};
  problem.transitions1 = {{3, BoolExpr::Var(3)}};
  problem.property = BoolExpr::createTrue();
  problem.bad = BoolExpr::createFalse();
  problem.usesStrictDualRailEqualityProperty = true;
  problem.inductionProperty =
      makeEqualityExpr(BoolExpr::Var(2), BoolExpr::Var(3));
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  EXPECT_TRUE(
      provesByInduction(problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1));
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionEngineCombinationalProblemReturnsImmediately) {
  KInductionProblem problem;
  problem.allSymbols = {2};
  problem.property = BoolExpr::createTrue();
  problem.bad = BoolExpr::createFalse();

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, KInductionStatus::Equivalent);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialEquivalenceResultReportsZeroCoverageWhenNoOutputsExist) {
  SequentialEquivalenceResult result;

  EXPECT_EQ(result.outputCoveragePercent(), 0.0);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsRequiresEngineProofWithoutCrossDesignStateCore) {
  const SignalKey out = makeSignalKey("out");
  const SignalKey stateA0 = makeSignalKey("stateA0");
  const SignalKey stateB0 = makeSignalKey("stateB0");
  const SignalKey stateA1 = makeSignalKey("stateA1");
  const SignalKey stateB1 = makeSignalKey("stateB1");

  SequentialDesignModel model0;
  model0.stateBits = {stateA0, stateB0};
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model0.inputVarByKey.emplace(stateA0, 2);
  model0.inputVarByKey.emplace(stateB0, 3);
  model0.displayNameByKey.emplace(out, "out[0]");
  model0.displayNameByKey.emplace(stateA0, "state_a[0]");
  model0.displayNameByKey.emplace(stateB0, "state_b[0]");
  model0.initialStateValueByKey.emplace(stateA0, false);
  model0.initialStateValueByKey.emplace(stateB0, false);
  model0.nextStateExprByStateKey.emplace(stateA0, BoolExpr::Var(2));
  model0.nextStateExprByStateKey.emplace(stateB0, BoolExpr::Var(3));
  model0.observedOutputExprByKey.emplace(
      out,
      BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3)));

  SequentialDesignModel model1;
  model1.stateBits = {stateA1, stateB1};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model1.inputVarByKey.emplace(stateA1, 4);
  model1.inputVarByKey.emplace(stateB1, 5);
  model1.displayNameByKey.emplace(out, "out[0]");
  model1.displayNameByKey.emplace(stateA1, "state_a[0]");
  model1.displayNameByKey.emplace(stateB1, "state_b[0]");
  model1.initialStateValueByKey.emplace(stateA1, false);
  model1.initialStateValueByKey.emplace(stateB1, false);
  model1.nextStateExprByStateKey.emplace(stateA1, BoolExpr::Var(4));
  model1.nextStateExprByStateKey.emplace(stateB1, BoolExpr::Var(5));
  model1.observedOutputExprByKey.emplace(
      out,
      BoolExpr::Not(BoolExpr::Or(
          BoolExpr::Not(BoolExpr::Var(4)),
          BoolExpr::Not(BoolExpr::Var(5)))));

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStdout();
  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::KInduction);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stdoutOutput = testing::internal::GetCapturedStdout();

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.bound, 1u);
  // The output is proved by strict k-induction from per-design init and
  // transition facts; no strategy summary may advertise side-proof coverage.
  EXPECT_EQ(stdoutOutput.find("sat_implied_outputs"), std::string::npos);
  EXPECT_EQ(stdoutOutput.find("abstract_equiv_outputs"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsDualRailDoesNotAdvertisePreEngineCertificates) {
  const SignalKey out = makeSignalKey("pdrDualRailNoPrecheckOut");

  SequentialDesignModel model0;
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model0.displayNameByKey.emplace(out, "no_precheck_out[0]");
  model0.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());

  SequentialDesignModel model1;
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model1.displayNameByKey.emplace(out, "no_precheck_out[0]");
  model1.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStdout();
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stdoutOutput = testing::internal::GetCapturedStdout();
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  // These fields belonged to deleted pre-engine proof paths.  The selected PDR
  // engine may still prove the trivial property, but the strategy must not mark
  // coverage through side implication or flush certificates.
  EXPECT_EQ(stdoutOutput.find("sat_implied_outputs"), std::string::npos);
  EXPECT_EQ(stdoutOutput.find("flush_certified_outputs"), std::string::npos);
  EXPECT_EQ(stdoutOutput.find("implication_conflict_limit"), std::string::npos);
  EXPECT_EQ(stdoutOutput.find("flush_conflict_limit"), std::string::npos);
  EXPECT_EQ(stderrOutput.find("dual-rail flush certificate"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailValidatesRiscvSizedFrameZeroSurface) {
  constexpr size_t kOutputCount = 99;
  SequentialDesignModel model0;
  SequentialDesignModel model1;

  for (size_t index = 0; index < kOutputCount; ++index) {
    const SignalKey out =
        makeSignalKey("pdrDualRailRiscvSizedFrameZeroOut" +
                      std::to_string(index));
    const SignalKey state =
        makeSignalKey("pdrDualRailRiscvSizedFrameZeroState" +
                      std::to_string(index));
    const size_t stateVar = 2000 + index;
    const std::string outputName =
        "riscv_sized_frame_zero_out[" + std::to_string(index) + "]";

    model0.allObservedOutputs.push_back(out);
    model0.observedOutputs.push_back(out);
    model0.displayNameByKey.emplace(out, outputName);
    addStateBitForTest(
        model0,
        state,
        stateVar,
        "riscv_sized_frame_zero_state[" + std::to_string(index) + "]",
        BoolExpr::createFalse());
    model0.initialStateValueByKey.emplace(state, false);
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(stateVar));

    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.displayNameByKey.emplace(out, outputName);
    model1.observedOutputExprByKey.emplace(out, BoolExpr::createFalse());
  }

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // RISC-V exposes 99 observed outputs.  Keep that medium surface inside the
  // exact frame-0 guard so PDR does not rely on abstract empty-cube witnesses
  // when reset/bootstrap facts are enough to prove the post-reset outputs.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, kOutputCount);
  EXPECT_EQ(result.totalOutputs, kOutputCount);
  EXPECT_EQ(
      stderrOutput.find("skipped dual-rail frame-0 validation"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailValidatesDynamicNodeSizedFrameZeroSurface) {
  constexpr size_t kOutputCount = 331;
  SequentialDesignModel model0;
  SequentialDesignModel model1;

  for (size_t index = 0; index < kOutputCount; ++index) {
    const SignalKey out =
        makeSignalKey("pdrDualRailDynamicNodeFrameZeroOut" +
                      std::to_string(index));
    const SignalKey state =
        makeSignalKey("pdrDualRailDynamicNodeFrameZeroState" +
                      std::to_string(index));
    const size_t stateVar = 5000 + index;
    const std::string outputName =
        "dynamic_node_frame_zero_out[" + std::to_string(index) + "]";

    model0.allObservedOutputs.push_back(out);
    model0.observedOutputs.push_back(out);
    model0.displayNameByKey.emplace(out, outputName);
    addStateBitForTest(
        model0,
        state,
        stateVar,
        "dynamic_node_frame_zero_state[" + std::to_string(index) + "]",
        BoolExpr::createFalse());
    model0.initialStateValueByKey.emplace(state, false);
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(stateVar));

    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.displayNameByKey.emplace(out, outputName);
    model1.observedOutputExprByKey.emplace(out, BoolExpr::createFalse());
  }

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Ternary obligations remove unrelated state from each exact output slice,
  // so PDR can prove this initialized 331-output surface without reduction.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, kOutputCount);
  EXPECT_EQ(result.totalOutputs, kOutputCount);
  EXPECT_EQ(
      stderrOutput.find("skipped dual-rail frame-0 validation"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailProvesVeryWideEquivalentSurface) {
  constexpr size_t kOutputCount = 385;
  SequentialDesignModel model0;
  SequentialDesignModel model1;

  for (size_t index = 0; index < kOutputCount; ++index) {
    const SignalKey out =
        makeSignalKey("pdrDualRailVeryWideEquivalentOut" +
                      std::to_string(index));
    const SignalKey state =
        makeSignalKey("pdrDualRailVeryWideEquivalentState" +
                      std::to_string(index));
    const size_t stateVar = 9000 + index;
    const std::string outputName =
        "very_wide_equivalent_out[" + std::to_string(index) + "]";

    model0.allObservedOutputs.push_back(out);
    model0.observedOutputs.push_back(out);
    model0.displayNameByKey.emplace(out, outputName);
    addStateBitForTest(
        model0,
        state,
        stateVar,
        "very_wide_equivalent_state[" + std::to_string(index) + "]",
        BoolExpr::createFalse());
    model0.initialStateValueByKey.emplace(state, false);
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(stateVar));

    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.displayNameByKey.emplace(out, outputName);
    model1.observedOutputExprByKey.emplace(out, BoolExpr::createFalse());
  }

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Ternary obligations let exact PDR prove every initialized output directly;
  // no validation/deferral layer or reduced transition system is involved.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, kOutputCount);
  EXPECT_EQ(result.totalOutputs, kOutputCount);
  EXPECT_EQ(
      stderrOutput.find("deferred wide dual-rail equivalent validation outputs=385"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsKiDualRailFindsProductionResidualMismatch) {
  constexpr size_t kResidualOutputs = 129;
  constexpr size_t kStateBitsPerDesign = 2049;
  auto testCase = makeLargeDualRailResidualCaseForTest(
      "kiDualRailProductionLargeResidual",
      kResidualOutputs,
      kStateBitsPerDesign);
  const SignalKey firstState0 =
      makeSignalKey("kiDualRailProductionLargeResidualState0_0");
  testCase.model0.initialStateValueByKey[firstState0] = true;

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(testCase.model0, testCase.model1, 1);

  // This exceeds the historical large-residual skip threshold.  The selected
  // KI path must still receive the real obligation and report a top-output
  // mismatch instead of pre-skipping the surface.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.coveredOutputs, kResidualOutputs + 1);
  EXPECT_EQ(result.totalOutputs, kResidualOutputs + 1);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
  EXPECT_NE(result.reason.find("large_residual_out[0]"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsImcDualRailRunsSelectedEngineDirectly) {
  constexpr size_t kResidualOutputs = 1;
  constexpr size_t kStateBitsPerDesign = 2049;
  const auto testCase = makeLargeDualRailResidualCaseForTest(
      "imcDualRailDirectEngine",
      kResidualOutputs,
      kStateBitsPerDesign,
      /*includeImpliedOutput=*/false);

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(testCase.model0, testCase.model1, 1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // IMC must enter its own interpolation engine directly. The held X versus
  // constant 0 is outside the steady-state mismatch predicate.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
  EXPECT_NE(
      stderrOutput.find("SEC diag: entering imc engine"),
      std::string::npos);
  EXPECT_EQ(stderrOutput.find("dual-rail imc"), std::string::npos);
  EXPECT_EQ(stderrOutput.find("k-induction problem"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsKiDualRailRemainsInconclusiveWhenNoOutputIsCovered) {
  constexpr size_t kStatePairs = 5;
  constexpr size_t kOutputs = kStatePairs * 2;
  SequentialDesignModel model0;
  SequentialDesignModel model1;

  for (size_t i = 0; i < kStatePairs; ++i) {
    const SignalKey out = makeSignalKey(
        "pdrDualRailZeroCoveredOutQ" + std::to_string(i));
    const SignalKey outN = makeSignalKey(
        "pdrDualRailZeroCoveredOutQN" + std::to_string(i));
    const SignalKey state0 = makeSignalKey(
        "pdrDualRailZeroCoveredState0" + std::to_string(i));
    const SignalKey state1 = makeSignalKey(
        "pdrDualRailZeroCoveredState1" + std::to_string(i));
    const size_t state0Var = 200 + i;
    const size_t state1Var = 300 + i;
    const std::string outputName =
        "zero_covered_out[" + std::to_string(i) + "]";
    const std::string outputNName =
        "zero_covered_out_n[" + std::to_string(i) + "]";

    model0.allObservedOutputs.push_back(out);
    model0.allObservedOutputs.push_back(outN);
    model0.observedOutputs.push_back(out);
    model0.observedOutputs.push_back(outN);
    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.allObservedOutputs.push_back(outN);
    model1.observedOutputs.push_back(outN);
    model0.displayNameByKey.emplace(out, outputName);
    model0.displayNameByKey.emplace(outN, outputNName);
    model1.displayNameByKey.emplace(out, outputName);
    model1.displayNameByKey.emplace(outN, outputNName);
    addStateBitForTest(
        model0,
        state0,
        state0Var,
        "left_zero_covered_q[" + std::to_string(i) + "]",
        BoolExpr::Var(state0Var));
    addStateBitForTest(
        model1,
        state1,
        state1Var,
        "right_zero_covered_q[" + std::to_string(i) + "]",
        BoolExpr::Not(BoolExpr::Var(state1Var)));
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(state0Var));
    model0.observedOutputExprByKey.emplace(
        outN, BoolExpr::Not(BoolExpr::Var(state0Var)));
    model1.observedOutputExprByKey.emplace(out, BoolExpr::Var(state1Var));
    model1.observedOutputExprByKey.emplace(
        outN, BoolExpr::Not(BoolExpr::Var(state1Var)));
  }

  const ScopedEnvVar batchLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
  const ScopedEnvVar leafLimit(
      "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
  SequentialEquivalenceStrategy kiStrategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  // The outputs are X on both sides in every frame, which signal
  // correspondence proves before any engine runs; this test is about what the
  // engine reports when it proves nothing itself.
  kiStrategy.setInternalRelationOptions(
      {true, true, true, /*signalCorrespondence=*/false});
  const auto kiResult = kiStrategy.runExtractedModels(model0, model1, 1);

  // A dual-rail residual engine that proves no top output must report zero
  // coverage, not reuse the original all-output coverage surface.
  EXPECT_EQ(kiResult.status, SequentialEquivalenceStatus::Inconclusive);
  EXPECT_EQ(kiResult.coveredOutputs, 0u);
  EXPECT_EQ(kiResult.totalOutputs, kOutputs);
  ASSERT_EQ(kiResult.skippedObservedOutputs.size(), kOutputs);
  EXPECT_NE(
      kiResult.reason.find("Dual-rail k-induction did not prove any output"),
      std::string::npos);
  EXPECT_NE(
      kiResult.skippedObservedOutputs.front().find(
          "k-induction proof was inconclusive"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsComparesResetUnanchoredOutputsOnThreeValuedValues) {
  const SignalKey rst = makeSignalKey("skipResetUnanchoredRst");
  const SignalKey data = makeSignalKey("skipResetUnanchoredData");
  const SignalKey good = makeSignalKey("skipResetUnanchoredGood");
  const SignalKey bad = makeSignalKey("skipResetUnanchoredBad");
  const SignalKey state0 = makeSignalKey("skipResetUnanchoredState0");
  const SignalKey state1 = makeSignalKey("skipResetUnanchoredState1");

  SequentialDesignModel model0;
  model0.environmentInputs = {rst, data};
  model0.stateBits = {state0};
  model0.allObservedOutputs = {good, bad};
  model0.observedOutputs = {good, bad};
  model0.inputVarByKey.emplace(rst, 2);
  model0.inputVarByKey.emplace(data, 4);
  model0.inputVarByKey.emplace(state0, 6);
  model0.displayNameByKey.emplace(rst, "rst");
  model0.displayNameByKey.emplace(data, "data[0]");
  model0.displayNameByKey.emplace(good, "good[0]");
  model0.displayNameByKey.emplace(bad, "bad[0]");
  model0.displayNameByKey.emplace(state0, "u_left.q[0]");
  model0.nextStateExprByStateKey.emplace(state0, BoolExpr::Not(BoolExpr::Var(2)));
  model0.observedOutputExprByKey.emplace(good, BoolExpr::Var(4));
  model0.observedOutputExprByKey.emplace(bad, BoolExpr::Var(6));

  SequentialDesignModel model1;
  model1.environmentInputs = {rst, data};
  model1.stateBits = {state1};
  model1.allObservedOutputs = {good, bad};
  model1.observedOutputs = {good, bad};
  model1.inputVarByKey.emplace(rst, 3);
  model1.inputVarByKey.emplace(data, 5);
  model1.inputVarByKey.emplace(state1, 7);
  model1.displayNameByKey.emplace(rst, "rst");
  model1.displayNameByKey.emplace(data, "data[0]");
  model1.displayNameByKey.emplace(good, "good[0]");
  model1.displayNameByKey.emplace(bad, "bad[0]");
  model1.displayNameByKey.emplace(state1, "u_right.q[0]");
  model1.nextStateExprByStateKey.emplace(state1, BoolExpr::createFalse());
  model1.observedOutputExprByKey.emplace(good, BoolExpr::Var(5));
  model1.observedOutputExprByKey.emplace(bad, BoolExpr::Var(7));

  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::KInduction);
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  // The bad output is top-visible, but its equality in 0/1 would require
  // assuming an internal flop correspondence. It is compared on three-valued
  // values instead: unknown against unknown on the first cycle, and a known 1
  // against a known 0 one cycle after `rst` is low.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.totalOutputs, 2u);
  EXPECT_NE(result.reason.find("bad[0]"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsBinaryNamesProvedOutputsNeverSeenKnown) {
  const SignalKey data = makeSignalKey("neverKnownData");
  const SignalKey heldOut = makeSignalKey("neverKnownHeldOut");
  const SignalKey loadedOut = makeSignalKey("neverKnownLoadedOut");
  // Per design a register that keeps its value for ever and one that loads
  // the input, each behind an output. No register has a start value.
  const auto design = [&](const std::string& name, size_t firstVar) {
    const SignalKey held = makeSignalKey("neverKnownHeld" + name);
    const SignalKey loaded = makeSignalKey("neverKnownLoaded" + name);
    SequentialDesignModel model;
    model.environmentInputs = {data};
    model.stateBits = {held, loaded};
    model.allObservedOutputs = {heldOut, loadedOut};
    model.observedOutputs = {heldOut, loadedOut};
    model.inputVarByKey.emplace(data, firstVar);
    model.inputVarByKey.emplace(held, firstVar + 2);
    model.inputVarByKey.emplace(loaded, firstVar + 4);
    model.displayNameByKey.emplace(data, "data[0]");
    model.displayNameByKey.emplace(heldOut, "held_out[0]");
    model.displayNameByKey.emplace(loadedOut, "loaded_out[0]");
    model.displayNameByKey.emplace(held, name + ".held[0]");
    model.displayNameByKey.emplace(loaded, name + ".loaded[0]");
    model.nextStateExprByStateKey.emplace(held, BoolExpr::Var(firstVar + 2));
    model.nextStateExprByStateKey.emplace(loaded, BoolExpr::Var(firstVar));
    model.observedOutputExprByKey.emplace(heldOut, BoolExpr::Var(firstVar + 2));
    model.observedOutputExprByKey.emplace(loadedOut, BoolExpr::Var(firstVar + 4));
    return model;
  };
  const auto model0 = design("u_left", 2);
  const auto model1 = design("u_right", 3);

  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    auto strategy = makeBinaryExtractedSecStrategy(engine);
    const auto result = strategy.runExtractedModels(model0, model1, 2);

    // Both outputs read state without a start value and are proved on
    // three-valued values. The held registers stay unknown for ever, so their
    // outputs never show a known value: the proof says nothing about them,
    // and the result names them.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_EQ(result.coveredOutputs, 2u);
    EXPECT_EQ(result.outputsProvedOnUnknownState, 2u);
    EXPECT_EQ(result.outputsNeverSeenKnown, std::vector<std::string>{"held_out[0]"});
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsBinaryAddsUpPartsThatLeaveOutputsOpen) {
  const SignalKey data = makeSignalKey("openPartsData");
  const SignalKey plainOut = makeSignalKey("openPartsPlainOut");
  const SignalKey loadedOut = makeSignalKey("openPartsLoadedOut");
  const SignalKey lastOut = makeSignalKey("openPartsLastOut");
  // Per design an output that is the input, a register that loads the input
  // behind an output, and behind the last output either the second of two
  // registers in a row that load the input, or a register that keeps its
  // value. No register has a start value.
  const auto design = [&](const std::string& name, size_t firstVar, bool held) {
    const SignalKey loaded = makeSignalKey("openPartsLoaded" + name);
    const SignalKey first = makeSignalKey("openPartsFirst" + name);
    const SignalKey last = makeSignalKey("openPartsLast" + name);
    SequentialDesignModel model;
    model.environmentInputs = {data};
    model.allObservedOutputs = {plainOut, loadedOut, lastOut};
    model.observedOutputs = {plainOut, loadedOut, lastOut};
    model.inputVarByKey.emplace(data, firstVar);
    model.displayNameByKey.emplace(data, "data[0]");
    model.displayNameByKey.emplace(plainOut, "plain_out[0]");
    model.displayNameByKey.emplace(loadedOut, "loaded_out[0]");
    model.displayNameByKey.emplace(lastOut, "last_out[0]");
    addStateBitForTest(model, loaded, firstVar + 2, name + ".loaded[0]",
                       BoolExpr::Var(firstVar));
    if (held) {
      addStateBitForTest(model, last, firstVar + 6, name + ".last[0]",
                         BoolExpr::Var(firstVar + 6));
    } else {
      addStateBitForTest(model, first, firstVar + 4, name + ".first[0]",
                         BoolExpr::Var(firstVar));
      addStateBitForTest(model, last, firstVar + 6, name + ".last[0]",
                         BoolExpr::Var(firstVar + 4));
    }
    model.observedOutputExprByKey.emplace(plainOut, BoolExpr::Var(firstVar));
    model.observedOutputExprByKey.emplace(loadedOut, BoolExpr::Var(firstVar + 2));
    model.observedOutputExprByKey.emplace(lastOut, BoolExpr::Var(firstVar + 6));
    return model;
  };
  // On so small a design the interpolation engine proves no output in 0/1
  // without a start state, and on three-valued values none beside a register
  // that stays unknown: each part of the run leaves outputs open.
  {
    auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Imc);
    const auto result = strategy.runExtractedModels(
        design("u_left", 2, false), design("u_right", 3, false), 2);
    // The two outputs behind registers are proved on three-valued values and
    // the first output is open: two of three, all three compared.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
    EXPECT_EQ(result.coveredOutputs, 3u);
    EXPECT_EQ(result.totalOutputs, 3u);
    EXPECT_EQ(result.outputsProvedOnUnknownState, 2u);
    EXPECT_TRUE(result.outputsNeverSeenKnown.empty());
    EXPECT_TRUE(result.skippedObservedOutputs.empty());
    ASSERT_TRUE(result.proofProgress.has_value());
    EXPECT_EQ(result.proofProgress->provenOutputs, 2u);
    EXPECT_EQ(result.proofProgress->totalOutputs, 3u);
  }
  {
    auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Imc);
    const auto result = strategy.runExtractedModels(
        design("u_left", 2, true), design("u_right", 3, true), 2);
    // Nothing is proved in either part. The outputs the three-valued part
    // left open are named, and none of them counts as proved there or as
    // never seen known.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Inconclusive);
    EXPECT_EQ(result.totalOutputs, 3u);
    EXPECT_EQ(result.outputsProvedOnUnknownState, 0u);
    EXPECT_TRUE(result.outputsNeverSeenKnown.empty());
    ASSERT_TRUE(result.proofProgress.has_value());
    EXPECT_EQ(result.proofProgress->provenOutputs, 0u);
    std::vector<std::string> open;
    for (const auto& output : result.proofProgress->unprovenOutputs) {
      open.push_back(output.name);
    }
    std::sort(open.begin(), open.end());
    EXPECT_EQ(open, (std::vector<std::string>{"last_out[0]", "loaded_out[0]"}));
    // Only the first output counts as compared; the other two are listed as
    // left out.
    EXPECT_EQ(result.coveredOutputs, 1u);
    EXPECT_EQ(result.proofProgress->totalOutputs, 1u);
    EXPECT_EQ(result.skippedObservedOutputs.size(), 2u);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsDualRailStartsNoEngineForOutputsThePassesProved) {
  const SignalKey data = makeSignalKey("provedByPassesData");
  const SignalKey out = makeSignalKey("provedByPassesOut");
  // Per design one register without a start value that loads the input,
  // behind the output.
  const auto design = [&](const std::string& name, size_t firstVar) {
    const SignalKey loaded = makeSignalKey("provedByPassesLoaded" + name);
    SequentialDesignModel model;
    model.environmentInputs = {data};
    model.allObservedOutputs = {out};
    model.observedOutputs = {out};
    model.inputVarByKey.emplace(data, firstVar);
    model.displayNameByKey.emplace(data, "data[0]");
    model.displayNameByKey.emplace(out, "out[0]");
    addStateBitForTest(model, loaded, firstVar + 2, name + ".loaded[0]",
                       BoolExpr::Var(firstVar));
    model.observedOutputExprByKey.emplace(out, BoolExpr::Var(firstVar + 2));
    return model;
  };
  const auto model0 = design("u_left", 2);
  const auto model1 = design("u_right", 3);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar kInductionDiag("KEPLER_SEC_KI_DIAG", "1");
  const ScopedEnvVar summaryStats("KEPLER_SEC_SUMMARY_STATS", "1");
  for (const SecEngine engine : {SecEngine::Pdr, SecEngine::KInduction}) {
    SCOPED_TRACE(engine == SecEngine::Pdr ? "PDR" : "k-induction");
    testing::internal::CaptureStdout();
    testing::internal::CaptureStderr();
    SequentialEquivalenceStrategy strategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        engine,
        SecEncoding::DualRailSteady);
    const auto result = strategy.runExtractedModels(model0, model1, 2);
    const std::string stderrOutput = testing::internal::GetCapturedStderr();
    const std::string stdoutOutput = testing::internal::GetCapturedStdout();

    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_EQ(result.coveredOutputs, 1u);
    EXPECT_EQ(result.totalOutputs, 1u);
    // The passes proved the output, so its obligation is true and the engine
    // has nothing to prove: PDR does not build its start formula and
    // k-induction is not started.
    EXPECT_NE(stdoutOutput.find("discharged_outputs=1/1"), std::string::npos)
        << stdoutOutput;
    EXPECT_EQ(stderrOutput.find("shared exact F[0] cache"), std::string::npos)
        << stderrOutput;
    EXPECT_EQ(stderrOutput.find("k-induction problem outputs="),
              std::string::npos)
        << stderrOutput;
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsBinaryComparesWideResetUnanchoredSurfaceOnThreeValuedValues) {
  const SignalKey rst = makeSignalKey("binaryImcWideResetUnanchoredRst");
  const SignalKey data = makeSignalKey("binaryImcWideResetUnanchoredData");
  const SignalKey state0 = makeSignalKey("binaryImcWideResetUnanchoredState0");
  const SignalKey state1 = makeSignalKey("binaryImcWideResetUnanchoredState1");

  SequentialDesignModel model0;
  model0.environmentInputs = {rst, data};
  model0.stateBits = {state0};
  model0.inputVarByKey.emplace(rst, 2);
  model0.inputVarByKey.emplace(data, 4);
  model0.inputVarByKey.emplace(state0, 6);
  model0.displayNameByKey.emplace(rst, "rst");
  model0.displayNameByKey.emplace(data, "data[0]");
  model0.displayNameByKey.emplace(state0, "u_left.q[0]");
  model0.nextStateExprByStateKey.emplace(state0, BoolExpr::Not(BoolExpr::Var(2)));

  SequentialDesignModel model1;
  model1.environmentInputs = {rst, data};
  model1.stateBits = {state1};
  model1.inputVarByKey.emplace(rst, 3);
  model1.inputVarByKey.emplace(data, 5);
  model1.inputVarByKey.emplace(state1, 7);
  model1.displayNameByKey.emplace(rst, "rst");
  model1.displayNameByKey.emplace(data, "data[0]");
  model1.displayNameByKey.emplace(state1, "u_right.q[0]");
  model1.nextStateExprByStateKey.emplace(state1, BoolExpr::createFalse());

  constexpr size_t kOutputCount = 64;
  for (size_t i = 0; i < kOutputCount; ++i) {
    const SignalKey out =
        makeSignalKey("binaryImcWideResetUnanchoredOut" + std::to_string(i));
    const std::string outputName =
        "binary_imc_reset_unanchored_out[" + std::to_string(i) + "]";
    model0.allObservedOutputs.push_back(out);
    model0.observedOutputs.push_back(out);
    model0.displayNameByKey.emplace(out, outputName);
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(6));

    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.displayNameByKey.emplace(out, outputName);
    model1.observedOutputExprByKey.emplace(out, BoolExpr::Var(7));
  }

  const std::vector<SecEngine> engines = {
      SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc};
  for (const SecEngine engine : engines) {
    auto strategy = makeBinaryExtractedSecStrategy(engine);
    const auto result = strategy.runExtractedModels(model0, model1, 1);

    // A fully reset-unanchored surface is compared on three-valued values,
    // with the engine of the run. Zero outputs compared in 0/1 are not
    // reported as a proof: the flops differ one cycle after `rst` is low.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
    EXPECT_EQ(result.bound, 1u);
    EXPECT_EQ(result.coveredOutputs, kOutputCount);
    EXPECT_EQ(result.totalOutputs, kOutputCount);
    EXPECT_EQ(result.outputsProvedOnUnknownState, 0u);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsDualRailSteadyIgnoresXContainingCycles) {
  const auto models = makeHeldRailModelsForTest(
      "dualRailXVersusBinary", std::nullopt, false);

  for (const SecEngine engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    SCOPED_TRACE(static_cast<int>(engine));
    SequentialEquivalenceStrategy strategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        engine,
        SecEncoding::DualRailSteady);
    const auto result =
        strategy.runExtractedModels(models.model0, models.model1, 2);

    // The steady-state property checks only cycles where both outputs are
    // binary-defined. An X-versus-binary cycle is outside that property.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_EQ(result.coveredOutputs, 1u);
    EXPECT_EQ(result.totalOutputs, 1u);
    EXPECT_TRUE(result.skippedObservedOutputs.empty());
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsBinaryImcRemapsBothTransitionRelations) {
  const auto models = makeHeldRailModelsForTest(
      "binaryImcTransitionRemap", false, false);
  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Imc);

  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsDualRailLeavesResidualsUncoveredWithoutPdrFallback) {
  const SignalKey good = makeSignalKey("dualRailResidualGood");
  const SignalKey residual0 = makeSignalKey("dualRailResidualState");
  const SignalKey residual1 = makeSignalKey("dualRailResidualStateN");
  const SignalKey data = makeSignalKey("dualRailResidualData");
  const SignalKey state0 = makeSignalKey("dualRailResidualState0");
  const SignalKey state1 = makeSignalKey("dualRailResidualState1");

  SequentialDesignModel model0;
  model0.environmentInputs = {data};
  model0.stateBits = {state0};
  model0.allObservedOutputs = {good, residual0, residual1};
  model0.observedOutputs = {good, residual0, residual1};
  model0.inputVarByKey.emplace(data, 4);
  model0.inputVarByKey.emplace(state0, 2);
  model0.displayNameByKey.emplace(data, "data[0]");
  model0.displayNameByKey.emplace(good, "proved_const[0]");
  model0.displayNameByKey.emplace(residual0, "residual_state[0]");
  model0.displayNameByKey.emplace(residual1, "residual_state_n[0]");
  model0.displayNameByKey.emplace(state0, "left_state_q[0]");
  model0.nextStateExprByStateKey.emplace(state0, BoolExpr::Var(2));
  model0.observedOutputExprByKey.emplace(good, BoolExpr::createTrue());
  model0.observedOutputExprByKey.emplace(residual0, BoolExpr::Var(2));
  model0.observedOutputExprByKey.emplace(residual1, BoolExpr::Not(BoolExpr::Var(2)));

  SequentialDesignModel model1;
  model1.environmentInputs = {data};
  model1.stateBits = {state1};
  model1.allObservedOutputs = {good, residual0, residual1};
  model1.observedOutputs = {good, residual0, residual1};
  model1.inputVarByKey.emplace(data, 5);
  model1.inputVarByKey.emplace(state1, 3);
  model1.displayNameByKey.emplace(data, "data[0]");
  model1.displayNameByKey.emplace(good, "proved_const[0]");
  model1.displayNameByKey.emplace(residual0, "residual_state[0]");
  model1.displayNameByKey.emplace(residual1, "residual_state_n[0]");
  model1.displayNameByKey.emplace(state1, "right_state_q[0]");
  model1.nextStateExprByStateKey.emplace(state1, BoolExpr::Not(BoolExpr::Var(3)));
  model1.observedOutputExprByKey.emplace(good, BoolExpr::createTrue());
  model1.observedOutputExprByKey.emplace(residual0, BoolExpr::Var(3));
  model1.observedOutputExprByKey.emplace(residual1, BoolExpr::Not(BoolExpr::Var(3)));

  {
    const ScopedEnvVar batchLimit(
        "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
    const ScopedEnvVar leafLimit(
        "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
    SequentialEquivalenceStrategy strategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        SecEngine::KInduction,
        SecEncoding::DualRailSteady);
    // Signal correspondence would prove the two residual outputs, X on both
    // sides, before the engine; this test is about the engine's own coverage.
    strategy.setInternalRelationOptions(
        {true, true, true, /*signalCorrespondence=*/false});
    const auto result = strategy.runExtractedModels(model0, model1, 1);

    // KI may report partial output coverage only for obligations it proved
    // itself; it must not invoke PDR behind the selected engine.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
    EXPECT_EQ(result.coveredOutputs, 1u);
    EXPECT_EQ(result.totalOutputs, 3u);
    ASSERT_EQ(result.skippedObservedOutputs.size(), 2u);
    EXPECT_NE(
        result.skippedObservedOutputs[0].find("k-induction proof was inconclusive"),
        std::string::npos);
    EXPECT_NE(
        result.skippedObservedOutputs[1].find("k-induction proof was inconclusive"),
        std::string::npos);

    SequentialEquivalenceStrategy pdrStrategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        SecEngine::Pdr,
        SecEncoding::DualRailSteady);
    const auto pdrResult = pdrStrategy.runExtractedModels(model0, model1, 1);

    // PDR proves the steady-state property for all three outputs. Permanent X
    // values are outside the guarded binary-mismatch predicate.
    EXPECT_EQ(pdrResult.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_EQ(pdrResult.coveredOutputs, 3u);
    EXPECT_EQ(pdrResult.totalOutputs, 3u);
    EXPECT_TRUE(pdrResult.skippedObservedOutputs.empty());

    SequentialEquivalenceStrategy imcStrategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        SecEngine::Imc,
        SecEncoding::DualRailSteady);
    const auto imcResult = imcStrategy.runExtractedModels(model0, model1, 1);

    EXPECT_EQ(imcResult.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_EQ(imcResult.coveredOutputs, 3u);
    EXPECT_EQ(imcResult.totalOutputs, 3u);
    EXPECT_TRUE(imcResult.skippedObservedOutputs.empty());
  }

  {
    const ScopedEnvVar batchLimit(
        "KEPLER_SEC_KI_DUAL_RAIL_BATCH_DECISION_LIMIT", "0");
    const ScopedEnvVar leafLimit(
        "KEPLER_SEC_KI_DUAL_RAIL_LEAF_DECISION_LIMIT", "0");
    const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

    testing::internal::CaptureStdout();
    testing::internal::CaptureStderr();
    SequentialEquivalenceStrategy strategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        SecEngine::KInduction,
        SecEncoding::DualRailSteady);
    strategy.setInternalRelationOptions(
        {true, true, true, /*signalCorrespondence=*/false});
    const auto result = strategy.runExtractedModels(model0, model1, 1);
    const std::string stdoutOutput = testing::internal::GetCapturedStdout();
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    // KI must honor the selected engine: a resource-limited KI proof keeps only
    // the dual-rail implied coverage and leaves residuals uncovered rather than
    // launching a hidden PDR retry.
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
    EXPECT_EQ(result.coveredOutputs, 1u);
    EXPECT_EQ(result.totalOutputs, 3u);
    ASSERT_EQ(result.skippedObservedOutputs.size(), 2u);
    EXPECT_NE(
        result.skippedObservedOutputs[0].find("k-induction proof was inconclusive"),
        std::string::npos);
    EXPECT_EQ(stdoutOutput.find("PDR repair"), std::string::npos);
    EXPECT_EQ(stderrOutput.find("PDR repair"), std::string::npos);
  }

  {
    const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");

    testing::internal::CaptureStdout();
    testing::internal::CaptureStderr();
    SequentialEquivalenceStrategy imcStrategy(
        nullptr,
        nullptr,
        KEPLER_FORMAL::Config::SolverType::KISSAT,
        SecEngine::Imc,
        SecEncoding::DualRailSteady);
    const auto imcResult = imcStrategy.runExtractedModels(model0, model1, 0);
    const std::string stdoutOutput = testing::internal::GetCapturedStdout();
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    // IMC has the same contract: selecting IMC must not silently run PDR.  On
    // this small model IMC may reach its own result directly, so the assertion
    // is about engine isolation rather than a forced coverage shape.
    EXPECT_EQ(imcResult.totalOutputs, 3u);
    EXPECT_EQ(stdoutOutput.find("PDR repair"), std::string::npos);
    EXPECT_EQ(stderrOutput.find("PDR repair"), std::string::npos);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailFindsResetlessTransitionMismatch) {
  constexpr size_t kDummyStatesPerDesign = 1024;
  const auto models =
      makeDelayedRailMismatchModelsForTest(kDummyStatesPerDesign);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 4);

  // Both arbitrary initial values reach opposite constants after one step, so
  // exact PDR must report the observable cycle-1 mismatch.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_NE(
      result.reason.find(
          "Counterexample reaches the first bad frame at cycle 1."),
      std::string::npos);
  EXPECT_NE(result.reason.find("Input trace:"), std::string::npos);
  EXPECT_NE(
      result.reason.find("Observed output mismatches at cycle 1:"),
      std::string::npos);
  EXPECT_NE(result.reason.find("delayed_out[0]"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailBuildsTheTraceAtTheDepthItFound) {
  auto models = makeDelayedRailMismatchModelsForTest(/*dummyStates=*/1024);
  const SignalKey agreeing = makeSignalKey("agreeingOutput");
  for (SequentialDesignModel* model : {&models.model0, &models.model1}) {
    model->allObservedOutputs.push_back(agreeing);
    model->observedOutputs.push_back(agreeing);
    model->observedOutputExprByKey.emplace(agreeing, BoolExpr::createTrue());
    model->displayNameByKey.emplace(agreeing, "agreeing_out[0]");
  }

  const ScopedEnvVar kiDiag("KEPLER_SEC_KI_DIAG", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 40);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_TRUE(result.witness.has_value());
  // PDR found the mismatch at cycle 1; no later cycle is searched for it.
  EXPECT_NE(stderrOutput.find("k-induction base coi k=1 "), std::string::npos);
  EXPECT_EQ(stderrOutput.find("k-induction base coi k=33 "), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailReportsTransientFrameZeroMismatch) {
  constexpr const char* kPrefix = "dualRailTransientStartupMismatch";
  auto models = makeHeldRailModelsForTest(kPrefix, false, true);
  const SignalKey state0 = makeSignalKey(std::string(kPrefix) + "State0");
  const SignalKey state1 = makeSignalKey(std::string(kPrefix) + "State1");
  models.model0.nextStateExprByStateKey.at(state0) = BoolExpr::createFalse();
  models.model1.nextStateExprByStateKey.at(state1) = BoolExpr::createFalse();

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(
      models.model0, models.model1, 2);

  // The cycle-zero values are binary-defined and opposite, even though both
  // designs transition to the same value afterward.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailFindsMismatchAlongsideXTrace) {
  constexpr const char* kPrefix = "dualRailMixedStartup";
  auto models = makeHeldRailModelsForTest(kPrefix, std::nullopt, true);
  const SignalKey input = makeSignalKey("dualRailMixedStartupInput");
  const SignalKey output = makeSignalKey(std::string(kPrefix) + "Output");
  const SignalKey state0 = makeSignalKey(std::string(kPrefix) + "State0");
  const SignalKey state1 = makeSignalKey(std::string(kPrefix) + "State1");
  for (SequentialDesignModel* model : {&models.model0, &models.model1}) {
    model->environmentInputs = {input};
    model->inputVarByKey.emplace(input, 3);
    model->displayNameByKey.emplace(input, "select[0]");
  }
  models.model0.nextStateExprByStateKey.at(state0) = BoolExpr::createFalse();
  models.model1.nextStateExprByStateKey.at(state1) = BoolExpr::createFalse();
  models.model0.observedOutputExprByKey.at(output) =
      BoolExpr::Or(BoolExpr::Var(2), BoolExpr::Var(3));
  models.model1.observedOutputExprByKey.at(output) =
      BoolExpr::And(BoolExpr::Var(3), BoolExpr::Not(BoolExpr::Var(2)));

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 2);

  // At cycle zero select=0 exposes X/0, while select=1 produces the defined
  // mismatch 1/0. The X trace must not hide the real counterexample.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailReportsDefinedBinaryMismatch) {
  const auto models = makeHeldRailModelsForTest(
      "dualRailDefinedMismatch", false, true);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 2);

  // Both sides are binary at frame zero: 01 versus 10 is a real mismatch.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDoesNotMineCrossDesignStateEqualities) {
  constexpr size_t kStateBitsPerDesign = 4097;
  const SignalKey out = makeSignalKey("smallOutputLargeStateOut");
  SequentialDesignModel model0;
  SequentialDesignModel model1;
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model0.displayNameByKey.emplace(out, "small_output_large_state_out[0]");
  model1.displayNameByKey.emplace(out, "small_output_large_state_out[0]");
  model0.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());
  model1.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());

  size_t nextLocalVar = 2;
  for (size_t i = 0; i < kStateBitsPerDesign; ++i) {
    const SignalKey state0 =
        makeSignalKey("smallOutputLargeStateLeft" + std::to_string(i));
    const SignalKey state1 =
        makeSignalKey("smallOutputLargeStateRight" + std::to_string(i));
    const size_t var0 = nextLocalVar++;
    const size_t var1 = nextLocalVar++;
    addStateBitForTest(
        model0,
        state0,
        var0,
        "small_output_large_state_q[" + std::to_string(i) + "]",
        BoolExpr::Var(var0));
    addStateBitForTest(
        model1,
        state1,
        var1,
        "small_output_large_state_q[" + std::to_string(i) + "]",
        BoolExpr::Var(var1));
  }

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  strategy.setInternalRelationOptions({false, false});
  const auto result = strategy.runExtractedModels(model0, model1, 0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // SEC engines must not assume that internal state from different designs is
  // related. With precoverage removed, this max_k=0 PDR run may remain
  // inconclusive, but it must still avoid cross-design state mining.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Inconclusive);
  EXPECT_EQ(result.coveredOutputs, 0u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_EQ(
      stderrOutput.find("cross-design internal state equality mining"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("SEC diag: inferring inductive state equalities"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsImcSkipsPreEngineStateMining) {
  const SignalKey out = makeSignalKey("imcNoPreMiningOut");
  const SignalKey state0 = makeSignalKey("imcNoPreMiningState0");
  const SignalKey state1 = makeSignalKey("imcNoPreMiningState1");

  SequentialDesignModel model0;
  SequentialDesignModel model1;
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model0.displayNameByKey.emplace(out, "imc_no_pre_mining_out[0]");
  model1.displayNameByKey.emplace(out, "imc_no_pre_mining_out[0]");
  model0.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());
  model1.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());
  addStateBitForTest(
      model0,
      state0,
      /*symbol=*/2,
      "imc_no_pre_mining_q0[0]",
      BoolExpr::Var(2));
  addStateBitForTest(
      model1,
      state1,
      /*symbol=*/3,
      "imc_no_pre_mining_q1[0]",
      BoolExpr::Var(3));

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  strategy.setInternalRelationOptions({false, false});
  const auto result = strategy.runExtractedModels(model0, model1, 0);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Classic IMC should start from interpolation/reachability, never from
  // assumed cross-design internal-state relations before the engine runs.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(
      stderrOutput.find("cross-design internal state equality mining"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("SEC diag: inferring inductive state equalities"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsKInductionDoesNotMineCrossDesignStateEqualities) {
  const SignalKey out = makeSignalKey("kiNoCrossStateOut");
  const SignalKey state0 = makeSignalKey("kiNoCrossState0");
  const SignalKey state1 = makeSignalKey("kiNoCrossState1");

  SequentialDesignModel model0;
  SequentialDesignModel model1;
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model0.displayNameByKey.emplace(out, "ki_no_cross_state_out[0]");
  model1.displayNameByKey.emplace(out, "ki_no_cross_state_out[0]");
  model0.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());
  model1.observedOutputExprByKey.emplace(out, BoolExpr::createTrue());
  addStateBitForTest(
      model0, state0, /*symbol=*/2, "ki_no_cross_state_q0[0]", BoolExpr::Var(2));
  addStateBitForTest(
      model1, state1, /*symbol=*/3, "ki_no_cross_state_q1[0]", BoolExpr::Var(3));

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  const auto result = strategy.runExtractedModels(model0, model1, 1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(
      stderrOutput.find("cross-design internal state equality mining"),
      std::string::npos);
  EXPECT_EQ(
      stderrOutput.find("SEC diag: inferring inductive state equalities"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsPdrDualRailFindsWideFrameZeroCounterexampleBeforeSkip) {
  constexpr size_t kObservedOutputs = 133;
  constexpr size_t kDummyStatesPerDesign = 4100;
  const auto models = makeWideFrameZeroMismatchModelsForTest(
      kObservedOutputs, kDummyStatesPerDesign);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 1);

  // The unrelated dummy flops keep this out of the small leaf certificate path.
  // PDR must still honor a concrete top-output frame-0 mismatch before any
  // residual output can be skipped as an inconclusive hard leaf.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_EQ(result.coveredOutputs, kObservedOutputs);
  EXPECT_EQ(result.totalOutputs, kObservedOutputs);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsKInductionDualRailFindsWideFrameZeroCounterexampleBeforeResidualProof) {
  constexpr size_t kObservedOutputs = 133;
  constexpr size_t kDummyStatesPerDesign = 4100;
  const auto models = makeWideFrameZeroMismatchModelsForTest(
      kObservedOutputs, kDummyStatesPerDesign);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 1);

  // KI residual batching must not bury a concrete input-only top-output edit
  // behind an expensive residual proof.  The pre-batch witness check keeps the
  // counterexample in the selected SEC engine path without using LEC fallback.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_EQ(result.coveredOutputs, kObservedOutputs);
  EXPECT_EQ(result.totalOutputs, kObservedOutputs);
  EXPECT_NE(
      result.reason.find("wide_frame_zero_probe[0]"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsImcDualRailFindsWideFrameZeroCounterexampleBeforeCraigBatching) {
  constexpr size_t kObservedOutputs = 133;
  constexpr size_t kDummyStatesPerDesign = 4100;
  const auto models = makeWideFrameZeroMismatchModelsForTest(
      kObservedOutputs, kDummyStatesPerDesign);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 1);

  // Large dual-rail IMC uses Craig batching for proof work, but concrete
  // frame-0 edits still have to be found by the selected IMC base query before
  // an early inconclusive batch can hide a later edited output.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_EQ(result.coveredOutputs, kObservedOutputs);
  EXPECT_EQ(result.totalOutputs, kObservedOutputs);
  EXPECT_NE(
      result.reason.find("wide_frame_zero_probe[0]"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsImcDualRailLeavesResetlessStateLeafInconclusive) {
  constexpr size_t kDummyStatesPerDesign = 1024;
  const auto models =
      makeDelayedRailMismatchModelsForTest(kDummyStatesPerDesign);

  SequentialEquivalenceStrategy strategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  const auto result =
      strategy.runExtractedModels(models.model0, models.model1, 4);

  // Both all-X startup states reach opposite binary constants after one
  // transition. The guarded steady-state property therefore has a real public
  // output mismatch at cycle 1, independent of any internal-state relation.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_NE(result.reason.find("delayed_out[0]"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsComparesOnlyResetUnanchoredOutputWithoutComparingState) {
  const SignalKey rst = makeSignalKey("keepOnlyResetUnanchoredRst");
  const SignalKey out = makeSignalKey("keepOnlyResetUnanchoredOut");
  const SignalKey state0 = makeSignalKey("keepOnlyResetUnanchoredState0");
  const SignalKey state1 = makeSignalKey("keepOnlyResetUnanchoredState1");

  SequentialDesignModel model0;
  model0.environmentInputs = {rst};
  model0.stateBits = {state0};
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model0.inputVarByKey.emplace(rst, 2);
  model0.inputVarByKey.emplace(state0, 4);
  model0.displayNameByKey.emplace(rst, "rst");
  model0.displayNameByKey.emplace(out, "only_out[0]");
  model0.displayNameByKey.emplace(state0, "u_left.q[0]");
  model0.nextStateExprByStateKey.emplace(state0, BoolExpr::Not(BoolExpr::Var(2)));
  model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(4));

  SequentialDesignModel model1;
  model1.environmentInputs = {rst};
  model1.stateBits = {state1};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model1.inputVarByKey.emplace(rst, 3);
  model1.inputVarByKey.emplace(state1, 5);
  model1.displayNameByKey.emplace(rst, "rst");
  model1.displayNameByKey.emplace(out, "only_out[0]");
  model1.displayNameByKey.emplace(state1, "u_right.q[0]");
  model1.nextStateExprByStateKey.emplace(state1, BoolExpr::createFalse());
  model1.observedOutputExprByKey.emplace(out, BoolExpr::Var(5));

  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::KInduction);
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  // Binary SEC may only compare top outputs.  If a top output's first
  // post-reset value is still an arbitrary internal flop value in each design,
  // comparing it in 0/1 would compare an internal design0 state bit with an
  // internal design1 state bit by implication.  On three-valued values the
  // first cycle is unknown against unknown, which is no difference; the
  // difference is the known 1 against the known 0 of the cycle after.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 1u);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_NE(result.reason.find("only_out[0]"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsRejectsWideStartupRelationWithoutStateRelations) {
  const SignalKey rst = makeSignalKey("wideStartupRelationRst");
  const SignalKey stateA0 = makeSignalKey("wideStartupRelationStateA0");
  const SignalKey stateB0 = makeSignalKey("wideStartupRelationStateB0");
  const SignalKey stateA1 = makeSignalKey("wideStartupRelationStateA1");
  const SignalKey stateB1 = makeSignalKey("wideStartupRelationStateB1");
  const SignalKey stateC1 = makeSignalKey("wideStartupRelationStateC1");

  SequentialDesignModel model0;
  model0.environmentInputs = {rst};
  model0.stateBits = {stateA0, stateB0};
  model0.inputVarByKey.emplace(rst, 2);
  model0.inputVarByKey.emplace(stateA0, 4);
  model0.inputVarByKey.emplace(stateB0, 6);
  model0.displayNameByKey.emplace(rst, "rst");
  model0.displayNameByKey.emplace(stateA0, "u_left.a_q[0]");
  model0.displayNameByKey.emplace(stateB0, "u_left.b_q[0]");
  model0.nextStateExprByStateKey.emplace(stateA0, BoolExpr::Var(6));
  model0.nextStateExprByStateKey.emplace(
      stateB0,
      BoolExpr::And(BoolExpr::Var(2), BoolExpr::createFalse()));

  SequentialDesignModel model1;
  model1.environmentInputs = {rst};
  model1.stateBits = {stateA1, stateB1, stateC1};
  model1.inputVarByKey.emplace(rst, 3);
  model1.inputVarByKey.emplace(stateA1, 5);
  model1.inputVarByKey.emplace(stateB1, 7);
  model1.inputVarByKey.emplace(stateC1, 9);
  model1.displayNameByKey.emplace(rst, "rst");
  model1.displayNameByKey.emplace(stateA1, "u_right.a_q[0]");
  model1.displayNameByKey.emplace(stateB1, "u_right.b_q[0]");
  model1.displayNameByKey.emplace(stateC1, "u_right.extra_q[0]");
  model1.nextStateExprByStateKey.emplace(stateA1, BoolExpr::Var(7));
  model1.nextStateExprByStateKey.emplace(stateB1, BoolExpr::createFalse());
  model1.nextStateExprByStateKey.emplace(stateC1, BoolExpr::createFalse());

  constexpr size_t kWideStartupRelationOutputs = 129;
  for (size_t i = 0; i < kWideStartupRelationOutputs; ++i) {
    const SignalKey out =
        makeSignalKey("wideStartupRelationOut" + std::to_string(i));
    const std::string outputName =
        "wide_startup_relation_out[" + std::to_string(i) + "]";
    model0.allObservedOutputs.push_back(out);
    model0.observedOutputs.push_back(out);
    model0.displayNameByKey.emplace(out, outputName);
    model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(4));
    model1.allObservedOutputs.push_back(out);
    model1.observedOutputs.push_back(out);
    model1.displayNameByKey.emplace(out, outputName);
    model1.observedOutputExprByKey.emplace(out, BoolExpr::Var(5));
  }

  // Without learned state relations, wide reset/bootstrap state-dependent
  // outputs cannot be proved by a cross-design startup relation.  Binary SEC
  // compares them on three-valued values and proves none of them from
  // internal element names: the run is inconclusive.  (With learning on, see
  // the end of this test.)
  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Pdr);
  strategy.setInternalRelationOptions({false, true});
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Inconclusive);
  EXPECT_EQ(result.totalOutputs, kWideStartupRelationOutputs);
  EXPECT_EQ(result.outputsProvedOnUnknownState, 0u);

  SequentialEquivalenceStrategy dualRailKiStrategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  dualRailKiStrategy.setInternalRelationOptions({false, true});
  const auto dualRailKiResult =
      dualRailKiStrategy.runExtractedModels(model0, model1, 1);
  EXPECT_EQ(dualRailKiResult.status, SequentialEquivalenceStatus::Inconclusive);
  EXPECT_EQ(dualRailKiResult.bound, 1u);
  EXPECT_EQ(dualRailKiResult.coveredOutputs, 0u);
  EXPECT_EQ(dualRailKiResult.totalOutputs, kWideStartupRelationOutputs);
  EXPECT_FALSE(dualRailKiResult.skippedObservedOutputs.empty());

  // With learning (the default), the registers are paired structurally: b_q
  // of both designs hold the same constant transition, and once merged the
  // a_q transitions coincide (van Eijk, 2000).  Both relations are certified
  // by induction from the boot state.  Binary SEC compares the
  // reset-unanchored outputs on three-valued values, as the dual-rail engines
  // do, and proves them there.
  auto learning = makeBinaryExtractedSecStrategy(SecEngine::Pdr);
  const auto learned = learning.runExtractedModels(model0, model1, 1);
  EXPECT_EQ(learned.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(learned.coveredOutputs, kWideStartupRelationOutputs);
  EXPECT_EQ(learned.outputsProvedOnUnknownState, kWideStartupRelationOutputs);
  EXPECT_TRUE(learned.skippedObservedOutputs.empty());
  SequentialEquivalenceStrategy learningDualRailKi(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::KInduction,
      SecEncoding::DualRailSteady);
  const auto learnedDualRail = learningDualRailKi.runExtractedModels(model0, model1, 1);
  EXPECT_EQ(learnedDualRail.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(learnedDualRail.coveredOutputs, kWideStartupRelationOutputs);

  SequentialEquivalenceStrategy dualRailImcStrategy(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  // Without an initial predicate, and with X/X internal relations disallowed,
  // IMC must not turn an X-only startup relation into an equivalence proof or
  // count guarded equality as output coverage. The 0/1 passes are off as
  // well: they prove each of these outputs by itself over the pair b_q.
  dualRailImcStrategy.setInternalRelationOptions({true, false, false});
  const auto dualRailImcResult =
      dualRailImcStrategy.runExtractedModels(model0, model1, 1);
  EXPECT_EQ(dualRailImcResult.status, SequentialEquivalenceStatus::Inconclusive);
  EXPECT_EQ(dualRailImcResult.bound, 1u);
  EXPECT_EQ(dualRailImcResult.coveredOutputs, 0u);
  EXPECT_EQ(dualRailImcResult.totalOutputs, kWideStartupRelationOutputs);
  EXPECT_EQ(
      dualRailImcResult.skippedObservedOutputs.size(),
      kWideStartupRelationOutputs);

  // With the default options the X/X relations b_q0 == b_q1 and then
  // a_q0 == a_q1 are certified by induction from the boot state, and IMC
  // proves the outputs from those certified relations.
  SequentialEquivalenceStrategy learningDualRailImc(
      nullptr,
      nullptr,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Imc,
      SecEncoding::DualRailSteady);
  const auto learnedImc = learningDualRailImc.runExtractedModels(model0, model1, 1);
  EXPECT_EQ(learnedImc.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(learnedImc.coveredOutputs, kWideStartupRelationOutputs);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsKeepsResetCombinationalOutputsCovered) {
  const SignalKey rst = makeSignalKey("keepResetCombRst");
  const SignalKey data = makeSignalKey("keepResetCombData");
  const SignalKey out = makeSignalKey("keepResetCombOut");
  const SignalKey state0 = makeSignalKey("keepResetCombState0");
  const SignalKey state1 = makeSignalKey("keepResetCombState1");

  SequentialDesignModel model0;
  model0.environmentInputs = {rst, data};
  model0.stateBits = {state0};
  model0.allObservedOutputs = {out};
  model0.observedOutputs = {out};
  model0.inputVarByKey.emplace(rst, 2);
  model0.inputVarByKey.emplace(data, 4);
  model0.inputVarByKey.emplace(state0, 6);
  model0.displayNameByKey.emplace(rst, "rst");
  model0.displayNameByKey.emplace(data, "data[0]");
  model0.displayNameByKey.emplace(out, "out[0]");
  model0.nextStateExprByStateKey.emplace(state0, BoolExpr::Var(6));
  model0.observedOutputExprByKey.emplace(out, BoolExpr::Var(4));

  SequentialDesignModel model1;
  model1.environmentInputs = {rst, data};
  model1.stateBits = {state1};
  model1.allObservedOutputs = {out};
  model1.observedOutputs = {out};
  model1.inputVarByKey.emplace(rst, 3);
  model1.inputVarByKey.emplace(data, 5);
  model1.inputVarByKey.emplace(state1, 7);
  model1.displayNameByKey.emplace(rst, "rst");
  model1.displayNameByKey.emplace(data, "data[0]");
  model1.displayNameByKey.emplace(out, "out[0]");
  model1.nextStateExprByStateKey.emplace(state1, BoolExpr::Not(BoolExpr::Var(7)));
  model1.observedOutputExprByKey.emplace(out, BoolExpr::Var(5));

  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Pdr);
  // Unconstrained startup state is represented exactly by F[0] = true. The
  // combinational output is independent of that state, so exact PDR proves it.
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsStopsOnUnsupportedFirstModelWithBoundaryReports) {
  auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  auto model1 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  model0.unsupportedReasons = {"unsupported sequential state"};

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_NE(result.reason.find("unsupported sequential state"), std::string::npos);
  EXPECT_EQ(result.extractedBoundaryReports.size(), 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsStopsOnUnsupportedSecondModelAfterFirstReports) {
  auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  auto model1 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  model1.unsupportedReasons = {"unsupported second side"};

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_NE(result.reason.find("unsupported second side"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsReportsAllConnectivitySkippedOutputs) {
  SequentialDesignModel model0;
  SequentialDesignModel model1;
  std::array<ConnectivitySkipOrigin, 5> origins = {
      ConnectivitySkipOrigin::NoDriver,
      ConnectivitySkipOrigin::MultiDriver,
      ConnectivitySkipOrigin::LogicalLoop,
      ConnectivitySkipOrigin::MultiClockDomain,
      ConnectivitySkipOrigin::OpaqueInternal};
  for (size_t i = 0; i < origins.size(); ++i) {
    const SignalKey key = makeSignalKey("skipped_out_" + std::to_string(i));
    const std::string name = "out" + std::to_string(i) + "[0]";
    model0.allObservedOutputs.push_back(key);
    model1.allObservedOutputs.push_back(key);
    model0.displayNameByKey.emplace(key, name);
    model1.displayNameByKey.emplace(key, name);
    model0.connectivitySkipInfoByKey.emplace(
        key, ConnectivitySkipInfo{origins[i], "left side"});
    model1.connectivitySkipInfoByKey.emplace(
        key, ConnectivitySkipInfo{origins[i], "right side"});
  }

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
  EXPECT_EQ(result.totalOutputs, origins.size());
  ASSERT_EQ(result.skippedObservedOutputs.size(), origins.size());
  const auto hasSkipText = [&](const char* text) {
    return std::any_of(
        result.skippedObservedOutputs.begin(),
        result.skippedObservedOutputs.end(),
        [&](const std::string& skipped) {
          return skipped.find(text) != std::string::npos;
        });
  };
  EXPECT_TRUE(hasSkipText("no-driver connectivity"));
  EXPECT_TRUE(hasSkipText("multi-driver connectivity"));
  EXPECT_TRUE(hasSkipText("logical-loop connectivity"));
  EXPECT_TRUE(hasSkipText("multi-clock-domain connectivity"));
  EXPECT_TRUE(hasSkipText("opaque-internal"));
  ASSERT_EQ(result.multiClockDomainSkippedOutputs.size(), 1u);
  EXPECT_NE(
      result.multiClockDomainSkippedOutputs.front().find("multi-clock-domain"),
      std::string::npos);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 1u);
  EXPECT_NE(result.opaqueCellSkippedOutputs.front().find("opaque-internal"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsThrowsOnMissingOutputExpression) {
  auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  auto model1 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  model1.observedOutputExprByKey.clear();

  auto strategy = makeBinaryExtractedSecStrategy();
  EXPECT_THROW(
      static_cast<void>(strategy.runExtractedModels(model0, model1, 1)),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsIgnoresStaleObservedOutputsOutsideCoverage) {
  auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  auto model1 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  const SignalKey extraKey = makeSignalKey("extra_observed");
  model0.observedOutputs.push_back(extraKey);
  model1.observedOutputs.push_back(extraKey);
  model0.displayNameByKey.emplace(extraKey, "extra[0]");
  model1.displayNameByKey.emplace(extraKey, "extra[0]");

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(model0, model1, 1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsAcceptsSameValueModelWithoutBuildingSatProblem) {
  const auto model = makeCombinationalExtractedModel(BoolExpr::Var(2));

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(model, model, 9);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_EQ(result.outputCoveragePercent(), 100.0);
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsEmitsSelectedEngineDiagnostics) {
  const auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  const auto model1 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  const std::array<std::pair<SecEngine, const char*>, 3> expected = {{
      {SecEngine::Pdr, "pdr engine"},
      {SecEngine::Imc, "imc engine"},
      {SecEngine::KInduction, "classic k-induction engine"},
  }};

  for (const auto& [engine, label] : expected) {
    testing::internal::CaptureStderr();
    auto strategy = makeBinaryExtractedSecStrategy(engine);
    const auto result = strategy.runExtractedModels(model0, model1, 1);
    const std::string stderrOutput = testing::internal::GetCapturedStderr();

    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
    EXPECT_NE(stderrOutput.find(label), std::string::npos);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RunExtractedModelsFormatsCompactCounterexampleWithoutDnlTraceback) {
  const auto model0 = makeCombinationalExtractedModel(BoolExpr::Var(2));
  const auto model1 = makeCombinationalExtractedModel(BoolExpr::createTrue());

  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::KInduction);
  const auto result = strategy.runExtractedModels(model0, model1, 0);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_NE(result.reason.find("Counterexample reaches"), std::string::npos);
  EXPECT_NE(result.reason.find("compact SEC released"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsInitialBadStateBeforeGrowingFrames) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.initialCondition = BoolExpr::Var(2);
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar secPdrTrace("KEPLER_SEC_PDR_TRACE", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 0u);
  EXPECT_NE(stderrOutput.find("bad_cube@F0"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineNoCopyPathPreservesDefaultBadNormalization) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.initialCondition = BoolExpr::Var(2);
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{2, BoolExpr::Var(2)}};
  problem.property = BoolExpr::Not(BoolExpr::Var(2));
  // Internal callers historically had their bad root normalized by run().
  // An inconsistent stored root must therefore use the copy fallback.
  problem.bad = BoolExpr::createFalse();

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineBuildsExactBootstrapFrameZeroFromResetPrefix) {
  KInductionProblem problem;
  problem.state0Symbols = {2, 3};
  problem.inputSymbols = {4};
  problem.allSymbols = {2, 3, 4};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{4, false}};
  // F[0] is incomplete because the bootstrap summary does not assign y.
  problem.bootstrapStateAssignments = {{2, false}};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  problem.transitions0.emplace_back(3, BoolExpr::createFalse());
  problem.bad = BoolExpr::Var(3);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_GE(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineKeepsExactRelationalBootstrapState) {
  KInductionProblem problem;
  constexpr size_t x = 2;
  constexpr size_t y = 3;
  constexpr size_t reset = 4;
  constexpr size_t data = 5;
  problem.state0Symbols = {x, y};
  problem.inputSymbols = {reset, data};
  problem.allSymbols = {x, y, reset, data};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};

  // Reset loads both registers from the same arbitrary input. After reset the
  // registers swap, so the exact x == y frontier is invariant. Treating the
  // incomplete constant summary as F[0] would admit 01 and report a spurious
  // 01 -> 10 counterexample.
  BoolExpr* resetAndData =
      BoolExpr::And(BoolExpr::Var(reset), BoolExpr::Var(data));
  BoolExpr* resetInactive = BoolExpr::Not(BoolExpr::Var(reset));
  problem.transitions0.emplace_back(
      x,
      BoolExpr::Or(
          resetAndData,
          BoolExpr::And(resetInactive, BoolExpr::Var(y))));
  problem.transitions0.emplace_back(
      y,
      BoolExpr::Or(
          resetAndData,
          BoolExpr::And(resetInactive, BoolExpr::Var(x))));
  problem.bad =
      BoolExpr::And(BoolExpr::Var(x), BoolExpr::Not(BoolExpr::Var(y)));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_GE(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineUsesResetImageDespiteCompleteDualRailBootstrapSummary) {
  KInductionProblem problem;
  constexpr size_t xOne = 2;
  constexpr size_t xZero = 3;
  constexpr size_t yOne = 4;
  constexpr size_t yZero = 5;
  constexpr size_t reset = 6;
  constexpr size_t data = 7;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {xOne, xZero, yOne, yZero};
  problem.inputSymbols = {reset, data};
  problem.allSymbols = {xOne, xZero, yOne, yZero, reset, data};
  problem.totalStateCount = problem.state0Symbols.size();
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.dualRailStatePairs = {
      DualRailSymbolPair{xOne, xZero},
      DualRailSymbolPair{yOne, yZero}};

  // A full-size ternary summary may lose reset-created relations: X versus 0
  // appears different even though reset loads both registers from the same
  // public input. F[0] must therefore come from the reset transition image.
  problem.bootstrapStateAssignments = {
      {xOne, true}, {xZero, true}, {yOne, false}, {yZero, true}};
  BoolExpr* resetInactive = BoolExpr::Not(BoolExpr::Var(reset));
  problem.transitions0 = {
      {xOne,
       BoolExpr::Or(
           BoolExpr::And(BoolExpr::Var(reset), BoolExpr::Var(data)),
           BoolExpr::And(resetInactive, BoolExpr::Var(xOne)))},
      {xZero,
       BoolExpr::Or(
           BoolExpr::And(
               BoolExpr::Var(reset), BoolExpr::Not(BoolExpr::Var(data))),
           BoolExpr::And(resetInactive, BoolExpr::Var(xZero)))},
      {yOne,
       BoolExpr::Or(
           BoolExpr::And(BoolExpr::Var(reset), BoolExpr::Var(data)),
           BoolExpr::And(resetInactive, BoolExpr::Var(yOne)))},
      {yZero,
       BoolExpr::Or(
           BoolExpr::And(
               BoolExpr::Var(reset), BoolExpr::Not(BoolExpr::Var(data))),
           BoolExpr::And(resetInactive, BoolExpr::Var(yZero)))}};
  problem.bad = BoolExpr::Or(
      BoolExpr::Xor(BoolExpr::Var(xOne), BoolExpr::Var(yOne)),
      BoolExpr::Xor(BoolExpr::Var(xZero), BoolExpr::Var(yZero)));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
  EXPECT_GE(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineResetPrefixStartsFromDualRailXInitialization) {
  KInductionProblem problem;
  constexpr size_t xOne = 2;
  constexpr size_t xZero = 3;
  constexpr size_t yOne = 4;
  constexpr size_t yZero = 5;
  constexpr size_t reset = 6;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {xOne, xZero};
  problem.state1Symbols = {yOne, yZero};
  problem.inputSymbols = {reset};
  problem.allSymbols = {xOne, xZero, yOne, yZero, reset};
  problem.totalStateCount = 4;
  problem.initializedStateCount = 4;
  problem.initialStateAssignments = {
      {xOne, true}, {xZero, true}, {yOne, true}, {yZero, true}};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.dualRailStatePairs = {
      DualRailSymbolPair{xOne, xZero},
      DualRailSymbolPair{yOne, yZero}};
  problem.transitions0 = {
      {xOne, BoolExpr::Var(xOne)}, {xZero, BoolExpr::Var(xZero)}};
  problem.transitions1 = {
      {yOne, BoolExpr::Var(yOne)}, {yZero, BoolExpr::Var(yZero)}};

  // This per-register summary claims 1 versus 0, but the exact reset prefix
  // preserves the real X versus X initialization through both hold flops.
  problem.bootstrapStateAssignments = {
      {xOne, true}, {xZero, false}, {yOne, false}, {yZero, true}};
  BoolExpr* bothDefined = BoolExpr::And(
      BoolExpr::Xor(BoolExpr::Var(xOne), BoolExpr::Var(xZero)),
      BoolExpr::Xor(BoolExpr::Var(yOne), BoolExpr::Var(yZero)));
  problem.bad = BoolExpr::And(
      bothDefined,
      BoolExpr::Xor(BoolExpr::Var(xOne), BoolExpr::Var(yOne)));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionBad = problem.bad;
  problem.inductionProperty = problem.property;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineSharesExactDualRailInitWithoutSharingBatchResults) {
  KInductionProblem sourceProblem;
  constexpr size_t xOne = 2;
  constexpr size_t xZero = 3;
  constexpr size_t yOne = 4;
  constexpr size_t yZero = 5;
  constexpr size_t reset = 6;
  sourceProblem.usesDualRailStateEncoding = true;
  sourceProblem.state0Symbols = {xOne, xZero};
  sourceProblem.state1Symbols = {yOne, yZero};
  sourceProblem.inputSymbols = {reset};
  sourceProblem.allSymbols = {xOne, xZero, yOne, yZero, reset};
  sourceProblem.totalStateCount = 4;
  sourceProblem.initializedStateCount = 4;
  sourceProblem.initialStateAssignments = {
      {xOne, true}, {xZero, true}, {yOne, true}, {yZero, true}};
  sourceProblem.resetBootstrapCycles = 1;
  sourceProblem.resetBootstrapInputs = {{reset, true}};
  sourceProblem.dualRailStatePairs = {
      DualRailSymbolPair{xOne, xZero},
      DualRailSymbolPair{yOne, yZero}};
  sourceProblem.transitions0 = {
      {xOne, BoolExpr::Var(xOne)}, {xZero, BoolExpr::Var(xZero)}};
  sourceProblem.transitions1 = {
      {yOne, BoolExpr::Var(yOne)}, {yZero, BoolExpr::Var(yZero)}};

  BoolExpr* bothDefined = BoolExpr::And(
      BoolExpr::Xor(BoolExpr::Var(xOne), BoolExpr::Var(xZero)),
      BoolExpr::Xor(BoolExpr::Var(yOne), BoolExpr::Var(yZero)));
  BoolExpr* guardedMismatch = BoolExpr::And(
      bothDefined,
      BoolExpr::Xor(BoolExpr::Var(xOne), BoolExpr::Var(yOne)));
  // The full source property reserves the support needed by either batch.
  sourceProblem.bad = BoolExpr::Or(guardedMismatch, BoolExpr::Var(xOne));
  sourceProblem.property = BoolExpr::Not(sourceProblem.bad);
  sourceProblem.inductionBad = sourceProblem.bad;
  sourceProblem.inductionProperty = sourceProblem.property;
  sourceProblem.observedOutputExprs0 = {BoolExpr::Var(xOne)};
  sourceProblem.observedOutputExprs1 = {BoolExpr::Var(yOne)};
  sourceProblem.dualRailOutputStrictEqualityExprs = {BoolExpr::Var(xOne)};

  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      sourceProblem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  KInductionProblem equivalentBatch = sourceProblem;
  equivalentBatch.bad = guardedMismatch;
  equivalentBatch.property = BoolExpr::Not(equivalentBatch.bad);
  equivalentBatch.inductionBad = equivalentBatch.bad;
  equivalentBatch.inductionProperty = equivalentBatch.property;
  KInductionProblem secondEquivalentBatch = sourceProblem;
  secondEquivalentBatch.bad = BoolExpr::Not(BoolExpr::Var(xOne));
  secondEquivalentBatch.property = BoolExpr::Not(secondEquivalentBatch.bad);
  secondEquivalentBatch.inductionBad = secondEquivalentBatch.bad;
  secondEquivalentBatch.inductionProperty =
      secondEquivalentBatch.property;
  KInductionProblem differentBatch = sourceProblem;
  differentBatch.bad = BoolExpr::Var(xOne);
  differentBatch.property = BoolExpr::Not(differentBatch.bad);
  differentBatch.inductionBad = differentBatch.bad;
  differentBatch.inductionProperty = differentBatch.property;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine equivalentEngine(
      equivalentBatch,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      0,
      exactInitCache);
  const auto equivalentResult = equivalentEngine.run(2);
  PDREngine secondEquivalentEngine(
      secondEquivalentBatch,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      0,
      exactInitCache);
  const auto secondEquivalentResult = secondEquivalentEngine.run(2);
  PDREngine differentEngine(
      differentBatch,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      0,
      exactInitCache);
  const auto differentResult = differentEngine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(equivalentResult.status, PDRStatus::Equivalent);
  EXPECT_EQ(secondEquivalentResult.status, PDRStatus::Equivalent);
  EXPECT_EQ(differentResult.status, PDRStatus::Different);
  EXPECT_EQ(differentResult.bound, 0u);
  const std::string built = "shared exact F[0] cache built";
  const size_t firstBuild = stderrOutput.find(built);
  ASSERT_NE(firstBuild, std::string::npos) << stderrOutput;
  EXPECT_EQ(stderrOutput.find(built, firstBuild + built.size()),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("shared exact F[0] cache reused"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared exact F[0] solver used for bad cube"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared exact F[0] solver used for init intersection"),
      std::string::npos)
      << stderrOutput;
  const std::string metadataBuilt = "immutable model metadata built";
  const size_t firstMetadataBuild = stderrOutput.find(metadataBuilt);
  ASSERT_NE(firstMetadataBuild, std::string::npos) << stderrOutput;
  EXPECT_EQ(stderrOutput.find(metadataBuilt,
                              firstMetadataBuild + metadataBuilt.size()),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("immutable model metadata reused"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("reusable invariant candidates stored"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("reusable invariant clauses certified"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("reusable invariant clauses injected"),
            std::string::npos)
      << stderrOutput;
  const std::string predecessorCreated =
      "predecessor cached solver created level=0";
  const size_t firstPredecessorBuild = stderrOutput.find(predecessorCreated);
  ASSERT_NE(firstPredecessorBuild, std::string::npos) << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find(
          predecessorCreated,
          firstPredecessorBuild + predecessorCreated.size()),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared exact F[0] predecessor solver reused"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineRunsIndependentPropertiesWithVerifierOwnedState) {
  KInductionProblem problem;
  constexpr size_t designState = 2;
  constexpr size_t monitorState = 3;
  problem.state0Symbols = {designState};
  problem.auxiliaryStateSymbols = {monitorState};
  problem.allSymbols = {designState, monitorState};
  problem.totalStateCount = 2;
  problem.initializedStateCount = 2;
  problem.initialStateAssignments = {
      {designState, false}, {monitorState, false}};
  problem.transitions0 = {{designState, BoolExpr::createTrue()}};
  problem.auxiliaryTransitions = {
      {monitorState, BoolExpr::createTrue()}};
  problem.property = BoolExpr::createTrue();
  problem.bad = BoolExpr::createFalse();

  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);

  BoolExpr* holdsAfterMonitor = BoolExpr::Or(
      BoolExpr::Not(BoolExpr::Var(monitorState)),
      BoolExpr::Var(designState));
  BoolExpr* failsAfterMonitor = BoolExpr::Or(
      BoolExpr::Not(BoolExpr::Var(monitorState)),
      BoolExpr::Not(BoolExpr::Var(designState)));

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  const auto proved = engine.run(2, holdsAfterMonitor);
  const auto different = engine.run(2, failsAfterMonitor);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Certified reachability invariants may be shared, but each supplied safety
  // property still gets an independent bad-state search and verdict.
  EXPECT_EQ(proved.status, PDRStatus::Equivalent);
  EXPECT_EQ(different.status, PDRStatus::Different);
  EXPECT_EQ(different.bound, 1u);
  EXPECT_NE(stderrOutput.find("reusable invariant clauses certified"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("reusable invariant clauses injected"),
            std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineRejectsUnfinishedFrameClausesBeforeCrossPropertyReuse) {
  KInductionProblem problem;
  constexpr size_t firstState = 2;
  constexpr size_t delayedState = 3;
  constexpr size_t otherFirstState = 4;
  constexpr size_t otherDelayedState = 5;
  problem.state0Symbols = {
      firstState, delayedState, otherFirstState, otherDelayedState};
  problem.allSymbols = problem.state0Symbols;
  problem.totalStateCount = 4;
  problem.initializedStateCount = 4;
  problem.initialStateAssignments = {
      {firstState, false},
      {delayedState, false},
      {otherFirstState, false},
      {otherDelayedState, false}};
  problem.transitions0 = {
      {firstState, BoolExpr::createTrue()},
      {delayedState, BoolExpr::Var(firstState)},
      {otherFirstState, BoolExpr::createTrue()},
      {otherDelayedState, BoolExpr::Var(otherFirstState)}};
  BoolExpr* delayedIsFalse = BoolExpr::Not(BoolExpr::Var(delayedState));
  BoolExpr* otherDelayedIsFalse =
      BoolExpr::Not(BoolExpr::Var(otherDelayedState));
  problem.property = delayedIsFalse;
  problem.bad = BoolExpr::Not(delayedIsFalse);

  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  // !delayed is true initially but is not inductive: first=1, delayed=0
  // transitions to delayed'=1. The first run therefore leaves it only in F1.
  const auto unfinished = engine.run(1);
  const auto proved = engine.run(1, BoolExpr::createTrue());
  // A second independent unfinished clause must be certified alone. The
  // FMCAD'11 removal loop permanently discarded the first rejected candidate.
  const auto otherUnfinished = engine.run(1, otherDelayedIsFalse);
  const auto otherProved = engine.run(1, BoolExpr::createTrue());
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(unfinished.status, PDRStatus::Inconclusive);
  EXPECT_EQ(proved.status, PDRStatus::Equivalent);
  EXPECT_EQ(otherUnfinished.status, PDRStatus::Inconclusive);
  EXPECT_EQ(otherProved.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("reusable invariant candidates stored"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("reusable invariant clauses certified"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("inductive_rejected=1"),
      std::string::npos)
      << stderrOutput;
  const std::string singleRejectedCertification =
      "reusable invariant clauses certified candidates=1 retained=0 "
      "initial_rejected=0 inductive_rejected=1";
  const size_t firstCertification =
      stderrOutput.find(singleRejectedCertification);
  ASSERT_NE(firstCertification, std::string::npos) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          singleRejectedCertification,
          firstCertification + singleRejectedCertification.size()),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find(
          "reusable invariant clauses certified candidates=2"),
      std::string::npos)
      << stderrOutput;
  // Direct Init contradictions do not need to enter the whole-model SAT owner.
  // Retaining those learned clauses across hundreds of batches once exhausted
  // CI memory on a large dual-rail design.
  EXPECT_NE(
      stderrOutput.find(
          "reusable invariant initial facts resolved=1 unresolved=0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("reusable invariant local init solver created"),
      std::string::npos)
      << stderrOutput;
  // Inductive certification is local to one candidate set. Retaining this SAT
  // owner across recursive batches caused whole-design transition cones to
  // accumulate beyond the CI memory limit.
  const std::string inductiveSolverCreated =
      "reusable invariant inductive local solver created";
  const size_t firstInductiveSolverCreation =
      stderrOutput.find(inductiveSolverCreated);
  ASSERT_NE(firstInductiveSolverCreation, std::string::npos) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          inductiveSolverCreated,
          firstInductiveSolverCreation + inductiveSolverCreated.size()),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("reusable invariant inductive solver reused"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineCumulativeCertificationBudgetDoesNotChangePropertyVerdict) {
  KInductionProblem problem;
  constexpr size_t firstState = 2;
  constexpr size_t delayedState = 3;
  problem.state0Symbols = {firstState, delayedState};
  problem.allSymbols = problem.state0Symbols;
  problem.totalStateCount = 2;
  problem.initializedStateCount = 2;
  problem.initialStateAssignments = {
      {firstState, false}, {delayedState, false}};
  problem.transitions0 = {
      {firstState, BoolExpr::createTrue()},
      {delayedState, BoolExpr::Var(firstState)}};
  BoolExpr* delayedIsFalse = BoolExpr::Not(BoolExpr::Var(delayedState));
  problem.property = delayedIsFalse;
  problem.bad = BoolExpr::Not(delayedIsFalse);
  problem.usesDualRailStateEncoding = true;

  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);

  EXPECT_EQ(engine.run(1).status, PDRStatus::Inconclusive);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  PDRQueryLimits limits{
      /*predecessorConflictLimit=*/100,
      /*predecessorDecisionLimit=*/100,
      /*blockingConflictLimit=*/100,
      /*blockingDecisionLimit=*/100,
      /*predecessorEncodingNodeLimit=*/0,
      /*predecessorNodeHintTargetLimit=*/0,
      /*invariantCertificationTotalTickLimit=*/0};
  const PDRResult boundedResult =
      engine.run(1, BoolExpr::createTrue(), limits);
  const auto retriedResult = engine.run(1, BoolExpr::createTrue());
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(boundedResult.status, PDRStatus::Equivalent);
  EXPECT_EQ(retriedResult.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find(
          "reusable invariant cumulative certification budget created "
          "ticks=0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "reusable invariant cumulative certification budget exhausted; "
          "disabling optional certification"),
      std::string::npos)
      << stderrOutput;
  // The later run must not retry pending candidates after the shared budget
  // is exhausted, and no uncertified clause may become reusable.
  EXPECT_EQ(
      stderrOutput.find("reusable invariant clauses certified"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineGuardsSharedHigherFrameSolverAcrossProperties) {
  KInductionProblem problem;
  constexpr size_t firstState = 2;
  constexpr size_t delayedState = 3;
  constexpr size_t otherFirstState = 4;
  constexpr size_t otherDelayedState = 5;
  constexpr size_t independentFirstState = 6;
  constexpr size_t independentDelayedState = 7;
  problem.state0Symbols = {
      firstState,
      delayedState,
      otherFirstState,
      otherDelayedState,
      independentFirstState,
      independentDelayedState};
  problem.allSymbols = problem.state0Symbols;
  problem.totalStateCount = 6;
  problem.initializedStateCount = 6;
  problem.initialStateAssignments = {
      {firstState, false},
      {delayedState, false},
      {otherFirstState, false},
      {otherDelayedState, false},
      {independentFirstState, false},
      {independentDelayedState, false}};
  problem.transitions0 = {
      {firstState, BoolExpr::createTrue()},
      {delayedState, BoolExpr::Var(firstState)},
      {otherFirstState, BoolExpr::createTrue()},
      {otherDelayedState, BoolExpr::Var(otherFirstState)},
      {independentFirstState, BoolExpr::createTrue()},
      {independentDelayedState, BoolExpr::Var(independentFirstState)}};
  problem.property = BoolExpr::createTrue();
  problem.bad = BoolExpr::createFalse();
  problem.usesStrictDualRailEqualityProperty = true;

  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      exactInitCache);

  BoolExpr* safeProperty = BoolExpr::Or(
      BoolExpr::Not(BoolExpr::Var(delayedState)),
      BoolExpr::Var(firstState));
  BoolExpr* otherSafeProperty = BoolExpr::Or(
      BoolExpr::Not(BoolExpr::Var(otherDelayedState)),
      BoolExpr::Var(otherFirstState));
  BoolExpr* combinedSafeProperty =
      BoolExpr::And(safeProperty, otherSafeProperty);
  BoolExpr* independentSafeProperty = BoolExpr::Or(
      BoolExpr::Not(BoolExpr::Var(independentDelayedState)),
      BoolExpr::Var(independentFirstState));
  BoolExpr* depthTwoFailure = BoolExpr::Not(BoolExpr::Var(delayedState));
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");

  testing::internal::CaptureStderr();
  // The first property creates a path-local solver. A disjoint property gets a
  // separate entry, while certified invariants can avoid later solver calls.
  const auto combinedProved = engine.run(3, combinedSafeProperty);
  const auto subsetProved = engine.run(3, safeProperty);
  const auto independentProved = engine.run(3, independentSafeProperty);
  const auto different = engine.run(3, depthTwoFailure);
  std::vector<PDRResult> repeatedSubsetResults;
  repeatedSubsetResults.reserve(20);
  // Repeated proved properties may finish from the certified invariant without
  // creating or retiring additional guarded SAT contexts.
  for (size_t iteration = 0; iteration < 20; ++iteration) {
    repeatedSubsetResults.push_back(engine.run(3, safeProperty));
  }
  // The combined parent's other child stays inside the same exact family
  // surface and reuses its learned clauses without touching the independent
  // entry.
  const auto siblingProved = engine.run(3, otherSafeProperty);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(combinedProved.status, PDRStatus::Equivalent);
  EXPECT_EQ(subsetProved.status, PDRStatus::Equivalent);
  EXPECT_EQ(independentProved.status, PDRStatus::Equivalent);
  EXPECT_EQ(different.status, PDRStatus::Different);
  EXPECT_EQ(different.bound, 2u);
  for (const PDRResult& repeatedResult : repeatedSubsetResults) {
    EXPECT_EQ(repeatedResult.status, PDRStatus::Equivalent);
  }
  EXPECT_EQ(siblingProved.status, PDRStatus::Equivalent);
  EXPECT_NE(
      stderrOutput.find("shared predecessor context activated run=1 level=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared predecessor context activated run=3 level=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared predecessor context activated run=4 level=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "shared predecessor solver pool selected level=1 run=1 entry=0 "
          "cache_hit=0 evicted=0 family_symbols=4"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "shared predecessor solver pool selected level=1 run=3 entry=1 "
          "cache_hit=0 evicted=0 family_symbols=2"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "shared predecessor solver pool selected level=1 run=4 entry=0 "
          "cache_hit=1 evicted=0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("restarted=1"),
      std::string::npos)
      << stderrOutput;
  const std::string createdLevelOne =
      "predecessor cached solver created level=1";
  const size_t firstCreation = stderrOutput.find(createdLevelOne);
  ASSERT_NE(firstCreation, std::string::npos) << stderrOutput;
  const size_t secondCreation = stderrOutput.find(
      createdLevelOne, firstCreation + createdLevelOne.size());
  ASSERT_NE(secondCreation, std::string::npos) << stderrOutput;
  EXPECT_EQ(stderrOutput.find(
                createdLevelOne, secondCreation + createdLevelOne.size()),
            std::string::npos)
      << stderrOutput;

  KInductionProblem guardedProblem = problem;
  guardedProblem.usesStrictDualRailEqualityProperty = false;
  auto guardedExactInitCache = std::make_shared<PDRExactInitCache>(
      guardedProblem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  PDREngine guardedEngine(
      guardedProblem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/0,
      guardedExactInitCache);
  testing::internal::CaptureStderr();
  const auto guardedCombined = guardedEngine.run(3, combinedSafeProperty);
  const auto guardedSubset = guardedEngine.run(3, safeProperty);
  const auto guardedSibling = guardedEngine.run(3, otherSafeProperty);
  std::vector<PDRResult> guardedRepeatedResults;
  guardedRepeatedResults.reserve(16);
  // Repeated guarded properties may finish from the certified invariant
  // without creating or retiring additional guarded SAT contexts.
  for (size_t iteration = 0; iteration < 16; ++iteration) {
    guardedRepeatedResults.push_back(guardedEngine.run(3, safeProperty));
  }
  const std::string guardedStderr =
      testing::internal::GetCapturedStderr();
  EXPECT_EQ(guardedCombined.status, PDRStatus::Equivalent);
  EXPECT_EQ(guardedSubset.status, PDRStatus::Equivalent);
  EXPECT_EQ(guardedSibling.status, PDRStatus::Equivalent);
  for (const PDRResult& repeatedResult : guardedRepeatedResults) {
    EXPECT_EQ(repeatedResult.status, PDRStatus::Equivalent);
  }
  EXPECT_NE(
      guardedStderr.find("reusable invariant clauses certified"),
      std::string::npos)
      << guardedStderr;
  EXPECT_NE(
      guardedStderr.find("reusable invariant clauses injected"),
      std::string::npos)
      << guardedStderr;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineFindsCounterexampleFromExactRelationalBootstrapState) {
  KInductionProblem problem;
  constexpr size_t x = 2;
  constexpr size_t y = 3;
  constexpr size_t reset = 4;
  constexpr size_t data = 5;
  problem.state0Symbols = {x, y};
  problem.inputSymbols = {reset, data};
  problem.allSymbols = {x, y, reset, data};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  // This complete but lossy summary excludes the concrete reset state that
  // reaches the mismatch. Neither F[0] nor its cube checks may rely on it.
  problem.bootstrapStateAssignments = {{x, true}, {y, true}};

  BoolExpr* resetAndData =
      BoolExpr::And(BoolExpr::Var(reset), BoolExpr::Var(data));
  BoolExpr* resetInactive = BoolExpr::Not(BoolExpr::Var(reset));
  problem.transitions0.emplace_back(
      x,
      BoolExpr::Or(
          resetAndData,
          BoolExpr::And(
              resetInactive, BoolExpr::Not(BoolExpr::Var(y)))));
  problem.transitions0.emplace_back(
      y,
      BoolExpr::Or(
          resetAndData,
          BoolExpr::And(resetInactive, BoolExpr::Var(x))));
  problem.bad =
      BoolExpr::And(BoolExpr::Var(x), BoolExpr::Not(BoolExpr::Var(y)));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Different);
  EXPECT_EQ(result.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineBootstrapPrefixEnforcesHistoricalDualRailValidity) {
  KInductionProblem problem;
  constexpr size_t target = 2;
  constexpr size_t mayBeOne = 3;
  constexpr size_t mayBeZero = 4;
  constexpr size_t reset = 5;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {target, mayBeOne, mayBeZero};
  problem.inputSymbols = {reset};
  problem.allSymbols = {target, mayBeOne, mayBeZero, reset};
  problem.totalStateCount = 3;
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{reset, true}};
  problem.bootstrapStateAssignments = {{mayBeOne, true}, {mayBeZero, true}};
  problem.dualRailStatePairs = {
      DualRailSymbolPair{mayBeOne, mayBeZero}};

  // The target can become true only from the invalid rail encoding 00. The
  // exact reset prefix must exclude that historical pseudo-state just as every
  // ordinary PDR frame does.
  problem.transitions0 = {
      {target,
       BoolExpr::Not(BoolExpr::Or(
           BoolExpr::Var(mayBeOne), BoolExpr::Var(mayBeZero)))},
      {mayBeOne, BoolExpr::createTrue()},
      {mayBeZero, BoolExpr::createTrue()}};
  problem.bad = BoolExpr::Var(target);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LazyTransitionSupportCacheIsSharedAcrossResolversWithoutDagRemap) {
  KInductionProblem problem;
  constexpr size_t combinedState = 10;
  constexpr size_t combinedInput = 11;
  constexpr size_t localState = 2;
  constexpr size_t localInput = 3;
  BoolExpr* localNext =
      BoolExpr::And(BoolExpr::Var(localState), BoolExpr::Var(localInput));

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->localToCombinedByDesign[0].emplace(localState, combinedState);
  lazyTransitions->localToCombinedByDesign[0].emplace(localInput, combinedInput);
  lazyTransitions->sourceByStateSymbol.emplace(
      combinedState, LazyTransitionSource{0, localNext});
  problem.lazyTransitions = lazyTransitions;
  problem.state0Symbols = {combinedState};
  problem.inputSymbols = {combinedInput};
  problem.allSymbols = {combinedState, combinedInput};

  {
    const TransitionExprResolver transitionByState(problem);
    const auto& support = transitionByState.support(combinedState);
    EXPECT_EQ(support, (std::set<size_t>{combinedState, combinedInput}));
    EXPECT_EQ(transitionByState.nodeCount(combinedState), 3u);
  }

  ASSERT_NE(
      lazyTransitions->supportByStateSymbol.find(combinedState),
      lazyTransitions->supportByStateSymbol.end());
  ASSERT_NE(
      lazyTransitions->nodeCountByStateSymbol.find(combinedState),
      lazyTransitions->nodeCountByStateSymbol.end());
  // Support and node-count queries must not force a lazy BoolExpr remap. In
  // BlackParrot PDR those queries happen across many output batches; sharing
  // this metadata avoids repeatedly
  // walking the same source DAGs before any transition needs SAT encoding.
  EXPECT_TRUE(lazyTransitions->remappedByStateSymbol.empty());

  const TransitionExprResolver secondTransitionByState(problem);
  EXPECT_EQ(
      secondTransitionByState.support(combinedState),
      (std::set<size_t>{combinedState, combinedInput}));
  EXPECT_EQ(secondTransitionByState.nodeCount(combinedState), 3u);
  EXPECT_TRUE(lazyTransitions->remappedByStateSymbol.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       LazyTransitionUnpublishedSupportIsRejected) {
  KInductionProblem problem;
  constexpr size_t combinedState0 = 10;
  constexpr size_t combinedState1 = 20;
  constexpr size_t localState = 2;
  constexpr size_t unpublishedLocal = 42;
  BoolExpr* localNext =
      BoolExpr::Xor(BoolExpr::Var(localState), BoolExpr::Var(unpublishedLocal));

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->localToCombinedByDesign[0].emplace(localState, combinedState0);
  lazyTransitions->localToCombinedByDesign[1].emplace(localState, combinedState1);
  lazyTransitions->sourceByStateSymbol.emplace(
      combinedState0, LazyTransitionSource{0, localNext});
  lazyTransitions->sourceByStateSymbol.emplace(
      combinedState1, LazyTransitionSource{1, localNext});
  problem.lazyTransitions = lazyTransitions;
  problem.state0Symbols = {combinedState0};
  problem.state1Symbols = {combinedState1};
  problem.allSymbols = {combinedState0, combinedState1};

  const TransitionExprResolver transitionByState(problem);
  EXPECT_THROW(
      static_cast<void>(transitionByState.support(combinedState0)),
      std::runtime_error);
  EXPECT_THROW(
      static_cast<void>(transitionByState.support(combinedState1)),
      std::runtime_error);
  EXPECT_EQ(
      lazyTransitions->localToCombinedByDesign[0].find(unpublishedLocal),
      lazyTransitions->localToCombinedByDesign[0].end());
  EXPECT_EQ(
      lazyTransitions->localToCombinedByDesign[1].find(unpublishedLocal),
      lazyTransitions->localToCombinedByDesign[1].end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       LazyDualRailTransitionSupportUsesBothRailsWithoutDagRemap) {
  KInductionProblem problem;
  constexpr size_t railOne = 10;
  constexpr size_t railZero = 11;
  constexpr size_t combinedInput = 12;
  constexpr size_t localState = 2;
  constexpr size_t localInput = 3;
  BoolExpr* localNext =
      BoolExpr::Xor(BoolExpr::Var(localState), BoolExpr::Var(localInput));

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->dualRailStateByLocalSymbolByDesign[0].emplace(
      localState, DualRailSymbolPair{railOne, railZero});
  lazyTransitions->localToCombinedByDesign[0].emplace(localInput, combinedInput);
  lazyTransitions->sourceByStateSymbol.emplace(
      railOne, LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailOne});
  problem.lazyTransitions = lazyTransitions;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {railOne, railZero};
  problem.inputSymbols = {combinedInput};
  problem.allSymbols = {railOne, railZero, combinedInput};

  const TransitionExprResolver transitionByState(problem);
  EXPECT_EQ(
      transitionByState.support(railOne),
      (std::set<size_t>{railOne, railZero, combinedInput}));
  // A support-only query must stay in the lazy source-expression layer; the
  // lifted dual-rail BoolExpr is materialized later only if SAT encoding needs
  // this transition.
  EXPECT_TRUE(lazyTransitions->remappedByStateSymbol.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       LazyDualRailMaterializationUsesRailsInsteadOfBinaryPrivateLeaves) {
  KInductionProblem problem;
  constexpr size_t railOne = 10;
  constexpr size_t railZero = 11;
  constexpr size_t combinedInput = 12;
  constexpr size_t localState = 2;
  constexpr size_t localInput = 3;
  BoolExpr* localNext =
      BoolExpr::Xor(BoolExpr::Var(localState), BoolExpr::Var(localInput));

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->dualRailStateByLocalSymbolByDesign[0].emplace(
      localState, DualRailSymbolPair{railOne, railZero});
  lazyTransitions->localToCombinedByDesign[0].emplace(localInput, combinedInput);
  lazyTransitions->sourceByStateSymbol.emplace(
      railOne, LazyTransitionSource{0, localNext, LazyTransitionRail::DualRailOne});
  problem.lazyTransitions = lazyTransitions;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {railOne, railZero};
  problem.inputSymbols = {combinedInput};
  problem.allSymbols = {railOne, railZero, combinedInput};

  const TransitionExprResolver transitionByState(problem);

  EXPECT_EQ(
      transitionByState.at(railOne)->getSupportVars(),
      (std::set<size_t>{railOne, railZero, combinedInput}));
  EXPECT_NE(
      lazyTransitions->remappedByStateSymbol.find(railOne),
      lazyTransitions->remappedByStateSymbol.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       LazyDualRailWideTargetSupportIsCollectedAsOneUnion) {
  KInductionProblem problem;
  constexpr size_t railOne = 10;
  constexpr size_t railZero = 11;
  constexpr size_t combinedInput = 12;
  constexpr size_t localState = 2;
  constexpr size_t localInput = 3;
  constexpr size_t targetBase = 100;
  constexpr size_t targetCount = 20;
  BoolExpr* localNext =
      BoolExpr::Xor(BoolExpr::Var(localState), BoolExpr::Var(localInput));

  auto lazyTransitions = std::make_shared<LazyTransitionStore>();
  lazyTransitions->dualRailStateByLocalSymbolByDesign[0].emplace(
      localState, DualRailSymbolPair{railOne, railZero});
  lazyTransitions->localToCombinedByDesign[0].emplace(localInput, combinedInput);
  problem.state0Symbols = {railOne, railZero};
  std::vector<size_t> targets;
  targets.reserve(targetCount);
  for (size_t index = 0; index < targetCount; ++index) {
    const size_t target = targetBase + index;
    const auto rail =
        (index % 2 == 0) ? LazyTransitionRail::DualRailOne
                         : LazyTransitionRail::DualRailZero;
    targets.push_back(target);
    problem.state0Symbols.push_back(target);
    lazyTransitions->sourceByStateSymbol.emplace(
        target, LazyTransitionSource{0, localNext, rail});
  }
  problem.lazyTransitions = lazyTransitions;
  problem.usesDualRailStateEncoding = true;
  problem.inputSymbols = {combinedInput};
  problem.allSymbols = problem.state0Symbols;
  problem.allSymbols.push_back(combinedInput);

  const TransitionExprResolver transitionByState(problem);
  const std::unordered_set<size_t> knownStateSymbols(
      problem.state0Symbols.begin(), problem.state0Symbols.end());
  std::unordered_set<size_t> stateSupport;
  std::unordered_set<size_t> allSupport;

  transitionByState.collectSupportForTargets(
      targets, knownStateSymbols, stateSupport, allSupport);

  EXPECT_EQ(stateSupport, (std::unordered_set<size_t>{railOne, railZero}));
  EXPECT_EQ(
      allSupport,
      (std::unordered_set<size_t>{railOne, railZero, combinedInput}));
  // This regression covers the dynamic-node dual-rail wall: wide lazy
  // dual-rail COIs should walk the shared source expression once as a union,
  // not populate one cached per-target support set before SAT even starts.
  EXPECT_TRUE(lazyTransitions->supportByStateSymbol.empty());
  EXPECT_TRUE(lazyTransitions->remappedByStateSymbol.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineConstrainsResetInputsOnFirstPostBootstrapStep) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.inputSymbols = {3, 4};
  problem.allSymbols = {2, 3, 4};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{3, true}, {4, false}};
  // The concrete reset prefix drives x=0, then deasserts the reset controls as
  // r=0 and g=1.  The abstract PDR F[0] summary contains only x=0, so a
  // level-0 predecessor query that forgets reset-input deassertion can invent
  // r=1,g=1 on the first normal step and falsely reach x'=1.
  problem.bootstrapStateAssignments = {{2, false}};
  problem.transitions0.emplace_back(
      2, BoolExpr::And(BoolExpr::Var(3), BoolExpr::Var(4)));
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  EXPECT_FALSE(
      findBaseCounterexample(
          problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 1)
          .has_value());

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineConstrainsResetInputsInPostBootstrapBadQueries) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.inputSymbols = {3, 4};
  problem.allSymbols = {2, 3, 4};
  problem.resetBootstrapCycles = 1;
  problem.resetBootstrapInputs = {{3, true}, {4, false}};
  problem.bootstrapStateAssignments = {{2, false}};
  problem.transitions0.emplace_back(2, BoolExpr::createFalse());
  // The bad predicate is input-only. PDR must still apply the post-reset
  // deasserted reset controls before deciding whether this is a real bad frame.
  problem.bad = BoolExpr::And(BoolExpr::Var(3), BoolExpr::Var(4));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  EXPECT_FALSE(
      findBaseCounterexample(
          problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 2)
          .has_value());

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(3);

  EXPECT_EQ(result.status, PDRStatus::Equivalent);
}






TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailBadCubeSkipsUnchangedFrameClauseSync) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  problem.totalStateCount = 1;
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(state));
  problem.initialStateAssignments = {{state, false}};
  problem.initializedStateCount = 1;
  problem.transitions0.emplace_back(state, BoolExpr::Var(state));
  problem.observedOutputExprs0 = {
      BoolExpr::Var(state),
      BoolExpr::Not(BoolExpr::Var(state))};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(),
      BoolExpr::createFalse()};
  problem.observedOutputNames = {"state_is_one", "state_is_zero"};
  problem.bad = BoolExpr::Or(
      BoolExpr::Var(state), BoolExpr::Not(BoolExpr::Var(state)));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  (void)engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Two output-bad formulas share the same frame and symbol surface. The
  // cached bad-cube solver should not rescan already synchronized frame clauses
  // before asking the second formula.
  EXPECT_NE(
      stderrOutput.find("bad cube cached frame clauses unchanged"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailHugeStateSurfaceCachesNarrowBadQueries) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  constexpr size_t invariantState = 3;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state, invariantState};
  problem.allSymbols = {state, invariantState};
  // Ariane has a multi-million-bit rail surface. Model only the cache-policy
  // signal here so the unit test stays tiny while still protecting that shape.
  problem.totalStateCount = 300000;
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(state)),
      BoolExpr::Not(BoolExpr::Var(invariantState)));
  problem.initialStateAssignments = {
      {state, false}, {invariantState, false}};
  problem.initializedStateCount = 2;
  problem.transitions0.emplace_back(state, BoolExpr::Var(state));
  problem.transitions0.emplace_back(invariantState, BoolExpr::createFalse());
  problem.observedOutputExprs0 = {
      BoolExpr::Var(state), BoolExpr::Var(state)};
  problem.observedOutputExprs1 = {
      BoolExpr::createFalse(), BoolExpr::createFalse()};
  problem.observedOutputNames = {
      "huge_state_bad_cube_cache_0", "huge_state_bad_cube_cache_1"};
  problem.originalObservedOutputCount = 278;
  problem.bad = BoolExpr::Var(state);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = BoolExpr::Not(BoolExpr::Var(invariantState));
  problem.inductionBad = BoolExpr::Var(invariantState);

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  testing::internal::CaptureStderr();
  PDREngine firstEngine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0,
                        exactInitCache);
  const auto firstResult = firstEngine.run(1);
  PDREngine secondEngine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0,
                         exactInitCache);
  const auto secondResult = secondEngine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(firstResult.status, PDRStatus::Equivalent) << stderrOutput;
  EXPECT_EQ(secondResult.status, firstResult.status) << stderrOutput;
  EXPECT_EQ(secondResult.bound, firstResult.bound) << stderrOutput;
  // F[0] is immutable across output batches. Bad-state queries must reuse the
  // exact predecessor SAT instance instead of retaining a duplicate Init CNF.
  EXPECT_NE(
      stderrOutput.find("shared exact F[0] solver used for bad cube"),
      std::string::npos)
      << stderrOutput;
  // Higher-frame caching is bounded by the exact SAT surface, not unrelated
  // state elsewhere in the design. The narrow query retains its solver while
  // the newly learned IC3 clause is streamed into that exact frame context.
  EXPECT_NE(
      stderrOutput.find("bad cube cached frame clauses added=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("shared exact F[0] symbols reused for bad cube"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("formula closed support reused"),
            std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("bad cube cached solver disabled"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("predecessor cached solver created level=1"),
            std::string::npos)
      << stderrOutput;
  // Frame closure caching is exact and applies to this non-local two-output
  // surface as well as the historical one-output residual-leaf case.
  EXPECT_NE(
      stderrOutput.find("predecessor frame symbol cache built level=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("predecessor target surface cached"),
            std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("predecessor target surface reused"),
            std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("predecessor cached solver disabled"),
            std::string::npos)
      << stderrOutput;
}












TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailKeepsSelectedSolverForBadCubeQueries) {
  KInductionProblem problem;
  std::vector<size_t> symbols;
  constexpr size_t kSmallStateCount = 6;
  symbols.reserve(kSmallStateCount);

  for (size_t i = 0; i < kSmallStateCount; ++i) {
    const size_t symbol = i + 2;
    symbols.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.initialStateAssignments.push_back({symbol, false});
    problem.transitions0.emplace_back(symbol, BoolExpr::createFalse());
  }

  problem.usesDualRailStateEncoding = true;
  problem.initialCondition = BoolExpr::createTrue();
  problem.initializedStateCount = problem.state0Symbols.size();
  problem.totalStateCount = problem.state0Symbols.size();
  problem.bad = BoolExpr::simplify(makeOrChain(symbols));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar proofConflictLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_BAD_CUBE_CONFLICT_LIMIT", "5000");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent) << stderrOutput;
  // Bad-cube queries are core PDR obligations. They should stay on the selected
  // engine solver rather than silently switching to a separate backend.
  EXPECT_EQ(
      stderrOutput.find("SEC PDR stats: bad cube query solver=cadical"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailBadCubeBudgetReturnsInconclusive) {
  KInductionProblem problem;
  constexpr size_t stateA = 2;
  constexpr size_t stateB = 3;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {stateA, stateB};
  problem.allSymbols = {stateA, stateB};
  problem.totalStateCount = 2;
  problem.transitions0 = {
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};

  // This contradiction is not unit-propagation trivial in CNF form.  With a
  // one-conflict local budget, the bad-cube query must return UNKNOWN and make
  // PDR inconclusive rather than treating UNKNOWN as "no bad cube".
  BoolExpr* bad = BoolExpr::And(
      BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB)),
      BoolExpr::And(
          BoolExpr::Or(BoolExpr::Not(BoolExpr::Var(stateA)), BoolExpr::Var(stateB)),
          BoolExpr::And(
              BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Not(BoolExpr::Var(stateB))),
              BoolExpr::Or(
                  BoolExpr::Not(BoolExpr::Var(stateA)),
                  BoolExpr::Not(BoolExpr::Var(stateB))))));
  problem.bad = BoolExpr::simplify(bad);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar conflictLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_BAD_CUBE_CONFLICT_LIMIT", "1");
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);

  EXPECT_EQ(result.status, PDRStatus::Inconclusive);
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailPredecessorZeroDecisionLimitIsUnbounded) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB};
  problem.allSymbols = {targetState, stateA, stateB};
  problem.totalStateCount = 3;

  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"single_output_unbounded"};
  problem.originalObservedOutputCount = 1266;

  const ScopedEnvVar decisionLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_DECISION_LIMIT", "0");
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different) << stderrOutput;
  // Zero means unlimited. Section V's incremental query must answer directly,
  // rather than turning this reachable predecessor into UNKNOWN.
  EXPECT_NE(
      stderrOutput.find("result=sat cached_assumptions=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("predecessor query budget exhausted"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailPredecessorResourceLimitReturnsInconclusive) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB};
  problem.allSymbols = {targetState, stateA, stateB};
  problem.totalStateCount = 3;

  // This four-clause formula excludes every assignment without simplifying to
  // a unit contradiction. It forces the predecessor SAT query to consume its
  // deliberately tiny local budget.
  BoolExpr* hardFalse = BoolExpr::And(
      BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB)),
      BoolExpr::And(
          BoolExpr::Or(BoolExpr::Not(BoolExpr::Var(stateA)),
                       BoolExpr::Var(stateB)),
          BoolExpr::And(
              BoolExpr::Or(BoolExpr::Var(stateA),
                           BoolExpr::Not(BoolExpr::Var(stateB))),
              BoolExpr::Or(BoolExpr::Not(BoolExpr::Var(stateA)),
                           BoolExpr::Not(BoolExpr::Var(stateB))))));
  problem.transitions0 = {
      {targetState, hardFalse},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"single_output_limited"};
  problem.originalObservedOutputCount = 129;

  const ScopedEnvVar conflictLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_CONFLICT_LIMIT", "1");
  const ScopedEnvVar decisionLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_DECISION_LIMIT", "1");
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Inconclusive) << stderrOutput;
  // UNKNOWN is not UNSAT. The local limit skips this output as inconclusive;
  // it must not retry the same proof obligation through another solver path.
  EXPECT_NE(
      stderrOutput.find("predecessor query budget exhausted"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("cached_assumptions=1"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("target_cube="), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("observed_outputs=1"), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("residual_budget="), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailPropagationResourceLimitContinuesCurrentRun) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t gateState = 3;
  constexpr size_t otherGateState = 4;
  constexpr size_t firstRailState = 10;
  constexpr size_t railPairCount = 16;

  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, gateState, otherGateState};
  problem.allSymbols = problem.state0Symbols;
  problem.transitions0 = {
      {targetState,
       BoolExpr::Or(BoolExpr::Var(gateState), BoolExpr::Var(otherGateState))},
      {gateState, BoolExpr::Var(gateState)},
      {otherGateState, BoolExpr::Var(otherGateState)}};
  for (size_t pair = 0; pair < railPairCount; ++pair) {
    const size_t mayBeOne = firstRailState + pair * 2;
    const size_t mayBeZero = mayBeOne + 1;
    problem.state0Symbols.push_back(mayBeOne);
    problem.state0Symbols.push_back(mayBeZero);
    problem.allSymbols.push_back(mayBeOne);
    problem.allSymbols.push_back(mayBeZero);
    problem.transitions0.emplace_back(mayBeOne, BoolExpr::Var(mayBeOne));
    problem.transitions0.emplace_back(mayBeZero, BoolExpr::Var(mayBeZero));
    problem.dualRailStatePairs.push_back(
        DualRailSymbolPair{mayBeOne, mayBeZero});
  }
  problem.totalStateCount = problem.state0Symbols.size();
  problem.initialCondition = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Var(targetState)),
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(gateState)),
                    BoolExpr::Not(BoolExpr::Var(otherGateState))));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"propagation_budget"};

  // F[0] makes the first blocker immediate. Propagating that blocker from
  // F[1] has a satisfiable predecessor and deliberately exceeds this tiny
  // decision budget. Figure 9 leaves the clause in F[1] and continues.
  const ScopedEnvVar conflictLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_CONFLICT_LIMIT", "0");
  const ScopedEnvVar decisionLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_DECISION_LIMIT", "1");
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Inconclusive) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("propagation left clause in frame"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("purpose=propagate"), std::string::npos)
      << stderrOutput;
  // Reaching the normal frame bound proves UNKNOWN did not abort the run.
  EXPECT_NE(
      stderrOutput.find("max frame budget exhausted"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREnginePredecessorQueryCountStopsDuringPropagation) {
  KInductionProblem problem;
  constexpr size_t state = 2;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {state};
  problem.allSymbols = {state};
  problem.totalStateCount = 1;
  // Keep the seed-clause set empty so PDR first learns !state in F[1]. The
  // first predecessor query blocks that bad cube; the next attempted query is
  // Figure 9 propagation of the learned clause.
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(state));
  problem.transitions0 = {{state, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Var(state);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      /*maxPredecessorQueries=*/1);
  const auto result = engine.run(3);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Inconclusive) << stderrOutput;
  EXPECT_EQ(result.bound, 1u) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "propagation stopped after predecessor query-count budget "
          "exhaustion"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      detail::countTextOccurrences(
          stderrOutput,
          "predecessor query-count budget exhausted limit=1"),
      1u)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailAesSizedSatLeafUsesIncrementalPredecessor) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB};
  problem.allSymbols = {targetState, stateA, stateB};
  problem.totalStateCount = 3;

  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"single_output_aes_sized_incremental"};
  problem.originalObservedOutputCount = 129;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Different) << stderrOutput;
  // Section V reuses the exact incremental SAT model as the predecessor. A SAT
  // answer must not rebuild the same complete query in a fresh solver.
  EXPECT_NE(
      stderrOutput.find("result=sat cached_assumptions=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("predecessor_cube="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("cached_query_us="),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("fallback=exact"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailBlockingQueryUsesFiniteRoleBudget) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB};
  problem.allSymbols = {targetState, stateA, stateB};
  problem.totalStateCount = 3;

  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"single_output_blocking_budget"};
  problem.originalObservedOutputCount = 1266;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  (void)engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Mandatory Figure 6 blocking receives one finite role-based budget. The
  // enclosing design's original output count does not select this policy.
  EXPECT_NE(
      stderrOutput.find("conflict_limit=250000"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("decision_limit=10000000"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("purpose=block"), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("residual_budget="), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineExplicitBatchProbeLimitsOverrideFullRoleBudget) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB};
  problem.allSymbols = problem.state0Symbols;
  problem.totalStateCount = problem.state0Symbols.size();
  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"explicit_batch_probe_budget"};

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  (void)engine.run(
      1, problem.property,
      PDRQueryLimits{/*predecessorConflictLimit=*/10000,
                     /*predecessorDecisionLimit=*/150000});
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_NE(stderrOutput.find("conflict_limit=10000"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("decision_limit=150000"), std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find("purpose=block"), std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("conflict_limit=250000"), std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailPredecessorUsesExactOnDemandStateSurface) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  constexpr size_t decoyState = 5;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB, decoyState};
  problem.allSymbols = {targetState, stateA, stateB, decoyState};
  problem.totalStateCount = 4;

  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)},
      {decoyState, BoolExpr::Var(decoyState)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"single_output_on_demand_cache"};
  problem.originalObservedOutputCount = 1266;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(
      problem,
      KEPLER_FORMAL::Config::SolverType::KISSAT);
  (void)engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  // Section V encodes the exact frame and target-transition cone on demand.
  // The decoy is absent from both, so existentially omitting it changes no SAT
  // answer and avoids carrying it through every incremental query.
  EXPECT_NE(
      stderrOutput.find(
          "predecessor_symbols=2 solver_symbols=3 cached_solver_symbols=3"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "predecessor cached solver created level=0 symbols=3"),
      std::string::npos)
      << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find("solver_symbols=4 cached_solver_symbols=4"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("predecessor frame symbol cache built level=0"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("predecessor transition encoder cached"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("predecessor target surface cached"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineExtendsIncrementalPredecessorSolverForWiderCone) {
  KInductionProblem problem;
  constexpr size_t targetA = 2;
  constexpr size_t targetB = 3;
  constexpr size_t sourceA = 4;
  constexpr size_t sourceB = 5;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetA, targetB, sourceA, sourceB};
  problem.allSymbols = problem.state0Symbols;
  problem.totalStateCount = problem.state0Symbols.size();
  problem.initialCondition = BoolExpr::createTrue();
  problem.initialStateAssignments = {
      {targetA, false},
      {targetB, false},
      {sourceA, false},
      {sourceB, false}};
  problem.transitions0 = {
      {targetA, BoolExpr::Var(sourceA)},
      {targetB, BoolExpr::Var(sourceB)},
      {sourceA, BoolExpr::createFalse()},
      {sourceB, BoolExpr::createFalse()}};
  problem.bad = BoolExpr::Or(
      BoolExpr::Var(targetA), BoolExpr::Var(targetB));
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(2);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Equivalent) << stderrOutput;
  const std::string frameZeroCreated =
      "predecessor cached solver created level=0";
  const size_t firstFrameZeroBuild = stderrOutput.find(frameZeroCreated);
  ASSERT_NE(firstFrameZeroBuild, std::string::npos) << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find(
          frameZeroCreated,
          firstFrameZeroBuild + frameZeroCreated.size()),
      std::string::npos)
      << stderrOutput;
  // A wider cone at the same PDR level extends the one incremental SAT
  // instance, while each distinct frame keeps its own exact solver context.
  EXPECT_NE(
      stderrOutput.find("predecessor cached solver surface extended"),
      std::string::npos)
      << stderrOutput;
  // Relation clauses already present in the incremental solver are retained;
  // extending the exact query adds only relations exposed by the new symbols.
  EXPECT_NE(
      stderrOutput.find(
          "predecessor relation surface extended added_symbols="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "predecessor transition encoder cache extended encoders="),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(
      stderrOutput.find(
          "predecessor cached solver frame sync source=full_frame"),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailHugeStateSurfaceCachesExactFrameZeroPredecessor) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  constexpr size_t stateA = 3;
  constexpr size_t stateB = 4;
  constexpr size_t decoyState = 5;
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols = {targetState, stateA, stateB, decoyState};
  problem.allSymbols = {targetState, stateA, stateB, decoyState};
  // Model Ariane's multi-million-bit rail surface without allocating it in the
  // unit test. Exact F[0] and T are shared across output batches even at this
  // width; later learned PDR frames still retain their bounded cache policy.
  problem.totalStateCount = 300000;

  problem.transitions0 = {
      {targetState, BoolExpr::Or(BoolExpr::Var(stateA), BoolExpr::Var(stateB))},
      {stateA, BoolExpr::Var(stateA)},
      {stateB, BoolExpr::Var(stateB)},
      {decoyState, BoolExpr::Var(decoyState)}};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;
  problem.observedOutputExprs0 = {BoolExpr::Var(targetState)};
  problem.observedOutputExprs1 = {BoolExpr::createFalse()};
  problem.observedOutputNames = {"huge_state_preparation_surface"};
  problem.originalObservedOutputCount = 278;

  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  const ScopedEnvVar pdrStatsInterval("KEPLER_SEC_PDR_STATS_INTERVAL", "1");
  auto exactInitCache = std::make_shared<PDRExactInitCache>(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  testing::internal::CaptureStderr();
  PDREngine firstEngine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0,
                        exactInitCache);
  const auto firstResult = firstEngine.run(1);
  PDREngine secondEngine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT, 0,
                         exactInitCache);
  const auto secondResult = secondEngine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(firstResult.status, secondResult.status);
  EXPECT_EQ(firstResult.bound, secondResult.bound);
  EXPECT_NE(stderrOutput.find("predecessor target surface cached"),
            std::string::npos)
      << stderrOutput;
  const std::string frameZeroCreated =
      "predecessor cached solver created level=0";
  const size_t firstFrameZeroBuild = stderrOutput.find(frameZeroCreated);
  ASSERT_NE(firstFrameZeroBuild, std::string::npos) << stderrOutput;
  EXPECT_EQ(stderrOutput.find(
                frameZeroCreated,
                firstFrameZeroBuild + frameZeroCreated.size()),
            std::string::npos)
      << stderrOutput;
  // The second output batch asks the same immutable level-zero predecessor
  // question. It should reuse the exact answer before rebuilding any target
  // preparation or invoking the already shared SAT solver.
  EXPECT_NE(
      stderrOutput.find(
          "predecessor result cache hit level=0 has_predecessor=1 "
          "has_model=1 shared_f0=1"),
      std::string::npos)
      << stderrOutput;
  EXPECT_NE(stderrOutput.find(
                "shared exact F[0] predecessor symbols reused"),
            std::string::npos)
      << stderrOutput;
  EXPECT_EQ(stderrOutput.find("predecessor cached solver disabled"),
            std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineDualRailPredecessorEncodingBudgetReturnsInconclusive) {
  KInductionProblem problem;
  constexpr size_t targetState = 2;
  std::vector<size_t> sourceStates;
  sourceStates.reserve(12);
  problem.usesDualRailStateEncoding = true;
  problem.state0Symbols.push_back(targetState);
  problem.allSymbols.push_back(targetState);
  for (size_t offset = 0; offset < 12; ++offset) {
    const size_t symbol = 3 + offset;
    sourceStates.push_back(symbol);
    problem.state0Symbols.push_back(symbol);
    problem.allSymbols.push_back(symbol);
    problem.transitions0.emplace_back(symbol, BoolExpr::Var(symbol));
  }
  problem.totalStateCount = problem.state0Symbols.size();
  problem.transitions0.emplace_back(targetState, makeOrChain(sourceStates));
  // This proof would normally build the target transition cone before solving
  // the predecessor query. Keep the artificial encoding limit tiny so the test
  // verifies the local inconclusive exit before expensive clause generation.
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(targetState));
  problem.bad = BoolExpr::Var(targetState);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = problem.property;
  problem.inductionBad = problem.bad;

  const ScopedEnvVar nodeLimit(
      "KEPLER_SEC_PDR_DUAL_RAIL_PREDECESSOR_ENCODING_NODE_LIMIT", "4");
  const ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStderr();
  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(1);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, PDRStatus::Inconclusive) << stderrOutput;
  EXPECT_NE(
      stderrOutput.find("predecessor encoding budget exhausted"),
      std::string::npos)
      << stderrOutput;
}









TEST_F(SequentialEquivalenceStrategyTests,
       PDREngineReturnsInconclusiveWhenZeroBudgetNeedsFrames) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.transitions0.emplace_back(2, BoolExpr::createTrue());
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.bad = BoolExpr::Var(2);
  problem.property = BoolExpr::Not(problem.bad);
  problem.inductionProperty = BoolExpr::createTrue();
  problem.inductionBad = BoolExpr::createFalse();

  PDREngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(0);

  EXPECT_EQ(result.status, PDRStatus::Inconclusive);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractDoesNotTreatResetAsInitialState) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  auto* top = createBootstrapPipelineTopWithStages(
      library, "top", invModel, andModel, 12);

  const auto model = SequentialDesignModel::extract(top);

  EXPECT_FALSE(model.hasUnsupportedFeatures());
  EXPECT_FALSE(model.stateBits.empty());
  // Reset controls the transition relation. Without a declared initializer it
  // must not constrain IC3's exact initial frame.
  EXPECT_TRUE(model.initialStateValueByKey.empty());
}

SNLDesign* createWideDffTopWithInit(
    NLLibrary* library,
    const std::string& name,
    const char* initValue) {
  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName(name));
  auto* topIn = SNLBusTerm::create(
      top, SNLTerm::Direction::Input, 3, 0, NLName("in"));
  auto* topClock = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut = SNLBusTerm::create(
      top, SNLTerm::Direction::Output, 3, 0, NLName("out"));

  auto* dffModel = NLDB0::getOrCreateDFF(4);
  auto* ff = SNLInstance::create(top, dffModel, NLName("ff0"));
  auto* netIn = SNLBusNet::create(top, 3, 0, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netQ = SNLBusNet::create(top, 3, 0, NLName("net_q"));

  auto* dataTerm = dffModel->getBusTerm(NLName("D"));
  auto* outputTerm = dffModel->getBusTerm(NLName("Q"));
  topClock->setNet(netClock);
  ff->getInstTerm(dffModel->getScalarTerm(NLName("C")))->setNet(netClock);
  for (int bit = 0; bit <= 3; ++bit) {
    topIn->getBit(bit)->setNet(netIn->getBit(bit));
    ff->getInstTerm(dataTerm->getBit(bit))->setNet(netIn->getBit(bit));
    ff->getInstTerm(outputTerm->getBit(bit))->setNet(netQ->getBit(bit));
    topOut->getBit(bit)->setNet(netQ->getBit(bit));
  }
  SNLInstParameter::create(
      ff, dffModel->getParameter(NLName("INIT")), initValue);
  return top;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsDFFInitParameter) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createDffTop(library, "top", invModel, false, false);
  auto* ff = top->getInstance(NLName("ff0"));
  ASSERT_NE(ff, nullptr);
  auto* initParam = ff->getModel()->getParameter(NLName("INIT"));
  ASSERT_NE(initParam, nullptr);
  SNLInstParameter::create(ff, initParam, "1'b1");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.initialStateValueByKey.size(), 1u);
  EXPECT_TRUE(extracted.initialStateValueByKey.begin()->second);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsDFFInitParameterZero) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createDffTop(library, "top", invModel, false, false);
  auto* ff = top->getInstance(NLName("ff0"));
  ASSERT_NE(ff, nullptr);
  auto* initParam = ff->getModel()->getParameter(NLName("INIT"));
  ASSERT_NE(initParam, nullptr);
  SNLInstParameter::create(ff, initParam, "1'b0");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.initialStateValueByKey.size(), 1u);
  EXPECT_FALSE(extracted.initialStateValueByKey.begin()->second);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractLeavesUnknownDFFInitUnconstrained) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createDffTop(library, "top", invModel, false, false);
  auto* ff = top->getInstance(NLName("ff0"));
  ASSERT_NE(ff, nullptr);
  auto* initParam = ff->getModel()->getParameter(NLName("INIT"));
  ASSERT_NE(initParam, nullptr);
  // An explicit all-x INIT (the NLDB0 default) must not constrain the state.
  SNLInstParameter::create(ff, initParam, "1'bx");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.initialStateValueByKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsWideDFFInitParameter) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  // INIT digits are MSB first: bit3=0, bit2=1, bit1=x (unconstrained), bit0=0.
  auto* top = createWideDffTopWithInit(library, "top", "4'b01x0");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 4u);
  EXPECT_EQ(extracted.initialStateValueByKey.size(), 3u);
  EXPECT_FALSE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[3]")));
  EXPECT_TRUE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[2]")));
  EXPECT_EQ(
      extracted.initialStateValueByKey.find(
          findKeyByDisplayName(extracted, "ff0.Q[1]")),
      extracted.initialStateValueByKey.end());
  EXPECT_FALSE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[0]")));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsAscendingBusDFFInitParameter) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));

  // A flip-flop primitive with ascending D/Q buses [0:3].
  auto* model = SNLDesign::create(
      primitives, SNLDesign::Type::Primitive, NLName("DFF_ASC"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("C"));
  auto* data =
      SNLBusTerm::create(model, SNLTerm::Direction::Input, 0, 3, NLName("D"));
  auto* output =
      SNLBusTerm::create(model, SNLTerm::Direction::Output, 0, 3, NLName("Q"));
  SNLParameter::create(
      model, NLName("INIT"), SNLParameter::Type::Binary, "4'bxxxx");
  SNLDesignModeling::BitTerms outputBits;
  SNLDesignModeling::BitTerms dataBits;
  for (int bit = 0; bit <= 3; ++bit) {
    outputBits.push_back(output->getBit(bit));
    dataBits.push_back(data->getBit(bit));
  }
  SNLDesignModeling::addClockToOutputsArcs(clock, outputBits);
  SNLDesignModeling::addInputsToClockArcs(dataBits, clock);
  SNLDesignModeling::SequentialModel sequentialModel;
  sequentialModel.kind = SNLDesignModeling::SequentialModel::Kind::FlipFlop;
  sequentialModel.clockedOn = makeSequentialTermExpression(clock);
  for (int bit = 0; bit <= 3; ++bit) {
    SNLDesignModeling::SequentialState state;
    state.nextState = makeSequentialTermExpression(data->getBit(bit));
    sequentialModel.states.push_back(std::move(state));
    sequentialModel.outputs.push_back(
        {output->getBit(bit), makeSequentialStateExpression(bit)});
  }
  SNLDesignModeling::setSequentialModel(model, sequentialModel);

  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName("top"));
  auto* topIn = SNLBusTerm::create(
      top, SNLTerm::Direction::Input, 0, 3, NLName("in"));
  auto* topClock = SNLScalarTerm::create(
      top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topOut = SNLBusTerm::create(
      top, SNLTerm::Direction::Output, 0, 3, NLName("out"));
  auto* ff = SNLInstance::create(top, model, NLName("ff0"));
  auto* netIn = SNLBusNet::create(top, 0, 3, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netQ = SNLBusNet::create(top, 0, 3, NLName("net_q"));
  topClock->setNet(netClock);
  ff->getInstTerm(model->getScalarTerm(NLName("C")))->setNet(netClock);
  for (int bit = 0; bit <= 3; ++bit) {
    topIn->getBit(bit)->setNet(netIn->getBit(bit));
    ff->getInstTerm(data->getBit(bit))->setNet(netIn->getBit(bit));
    ff->getInstTerm(output->getBit(bit))->setNet(netQ->getBit(bit));
    topOut->getBit(bit)->setNet(netQ->getBit(bit));
  }
  // Canonical digit 0 is the declared leftmost index (bit 0 for [0:3]).
  SNLInstParameter::create(
      ff, model->getParameter(NLName("INIT")), "4'b01x0");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 4u);
  EXPECT_EQ(extracted.initialStateValueByKey.size(), 3u);
  EXPECT_FALSE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[0]")));
  EXPECT_TRUE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[1]")));
  EXPECT_EQ(
      extracted.initialStateValueByKey.find(
          findKeyByDisplayName(extracted, "ff0.Q[2]")),
      extracted.initialStateValueByKey.end());
  EXPECT_FALSE(extracted.initialStateValueByKey.at(
      findKeyByDisplayName(extracted, "ff0.Q[3]")));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractIgnoresNonCanonicalDFFInit) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createDffTop(library, "top", invModel, false, false);
  auto* ff = top->getInstance(NLName("ff0"));
  ASSERT_NE(ff, nullptr);
  auto* initParam = ff->getModel()->getParameter(NLName("INIT"));
  ASSERT_NE(initParam, nullptr);
  // Only the canonical sized-binary form (written by the naja frontends) is
  // harvested; anything else leaves the state unconstrained.
  SNLInstParameter::create(ff, initParam, "1'h1");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.initialStateValueByKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractIgnoresWidthMismatchedDFFInit) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  // The canonical form always covers the whole Q output; a width-mismatched
  // INIT did not come from a naja frontend and leaves the state unconstrained.
  auto* top = createWideDffTopWithInit(library, "top", "2'b11");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.initialStateValueByKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsComplementedDFFInitParameter) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_Q_QN_INIT", "Q", "QN");
  SNLParameter::create(
      model, NLName("INIT"), SNLParameter::Type::Binary, "1'bx");
  auto* top = createSequentialOutputPairTop(library, "top", model, "Q", "QN");
  auto* ff = top->getInstance(NLName("ff0"));
  ASSERT_NE(ff, nullptr);
  SNLInstParameter::create(
      ff, model->getParameter(NLName("INIT")), "1'b1");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.complementedStateRelations.size(), 1u);
  // State keys hold values in their own pin polarity: the Q key stores the
  // INIT digit, the QN key stores its complement.
  const auto primaryKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  const auto complementKey = findKeyByDisplayName(extracted, "ff0.QN[0]");
  ASSERT_EQ(extracted.initialStateValueByKey.size(), 2u);
  EXPECT_TRUE(extracted.initialStateValueByKey.at(primaryKey));
  EXPECT_FALSE(extracted.initialStateValueByKey.at(complementKey));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsSlangInitialBlock) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "sec_slang_initial_block",
      R"(module sec_slang_initial_block(
  input  logic clk,
  input  logic d,
  output logic q
);
  logic r;
  initial r = 1'b1;
  always_ff @(posedge clk) r <= d;
  assign q = r;
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.initialStateValueByKey.size(), 1u);
  EXPECT_TRUE(extracted.initialStateValueByKey.begin()->second);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractHarvestsSlangDeclarationInitializer) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "sec_slang_decl_init",
      R"(module sec_slang_decl_init(
  input  logic clk,
  input  logic d,
  output logic q
);
  logic r = 1'b0;
  always_ff @(posedge clk) r <= d;
  assign q = r;
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.initialStateValueByKey.size(), 1u);
  EXPECT_FALSE(extracted.initialStateValueByKey.begin()->second);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSupportsGenericComplementedStateNames) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.complementedStateRelations.size(), 1u);
  EXPECT_EQ(
      extracted.complementedStateRelations.front().primaryKey,
      extracted.stateBits.front());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractUsesStructuredScanMuxEquation) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* primitive = createScanMuxSequentialModel(primitives, "SCAN_FF");
  auto* top = createScanMuxSequentialTop(library, "top", primitive);

  const auto extracted = SequentialDesignModel::extract(top);

  ASSERT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 1u);
  auto* next = extracted.nextStateExprByStateKey.at(extracted.stateBits.front());
  const auto data = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "data[0]"));
  const auto scanEnable = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "scan_enable[0]"));
  const auto scanInput = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "scan_input[0]"));
  EXPECT_FALSE(next->evaluate(
      {{data, true}, {scanEnable, false}, {scanInput, false}}));
  EXPECT_TRUE(next->evaluate(
      {{data, false}, {scanEnable, false}, {scanInput, true}}));
  EXPECT_FALSE(next->evaluate(
      {{data, false}, {scanEnable, true}, {scanInput, true}}));
  EXPECT_TRUE(next->evaluate(
      {{data, true}, {scanEnable, true}, {scanInput, false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractUsesLibertyScanModelForQnOnlyCell) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  SNLLibertyConstructor constructor(primitives);
  const char* bazelLibertyPath = std::getenv("NAJA_FF_SCAN_LIB");
  constructor.construct(bazelLibertyPath != nullptr
                            ? std::filesystem::path(bazelLibertyPath)
                            : repoRootForSecTests() / "thirdparty" / "naja" /
                                  "test" / "nl" / "formats" / "liberty" /
                                  "benchmarks" / "tests" / "FF_scan.lib");
  auto* primitive = primitives->getSNLDesign(NLName("FFSCAN"));
  ASSERT_NE(primitive, nullptr);

  auto* top = SNLDesign::create(
      library, SNLDesign::Type::Standard, NLName("top"));
  auto* instance = SNLInstance::create(top, primitive, NLName("ff0"));
  for (const auto* pinName : {"D", "SE", "SI", "CK", "QN"}) {
    auto* primitiveTerm = primitive->getScalarTerm(NLName(pinName));
    const auto direction = primitiveTerm->getDirection();
    auto* topTerm = SNLScalarTerm::create(top, direction, NLName(pinName));
    auto* net = SNLScalarNet::create(top, NLName(std::string("net_") + pinName));
    topTerm->setNet(net);
    instance->getInstTerm(primitiveTerm)->setNet(net);
  }

  const auto extracted = SequentialDesignModel::extract(top);

  ASSERT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 1u);
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.QN[0]");
  EXPECT_EQ(extracted.stateBits.front(), stateKey);
  EXPECT_EQ(
      std::find(extracted.environmentInputs.begin(),
                extracted.environmentInputs.end(), stateKey),
      extracted.environmentInputs.end());
  auto* next = extracted.nextStateExprByStateKey.at(stateKey);
  const auto data = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "D[0]"));
  const auto scanEnable = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "SE[0]"));
  const auto scanInput = extracted.inputVarByKey.at(
      findKeyByDisplayName(extracted, "SI[0]"));
  EXPECT_FALSE(next->evaluate(
      {{data, true}, {scanEnable, false}, {scanInput, false}}));
  EXPECT_TRUE(next->evaluate(
      {{data, false}, {scanEnable, false}, {scanInput, true}}));
  EXPECT_FALSE(next->evaluate(
      {{data, false}, {scanEnable, true}, {scanInput, true}}));
  EXPECT_TRUE(next->evaluate(
      {{data, true}, {scanEnable, true}, {scanInput, false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTracksVectorStateBitsPerOutputTerm) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createBusSequentialModel(primitives, "DFF_BUS");
  auto* top = createBusSequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 2u);

  const auto in0Key = findKeyByDisplayName(extracted, "in[0]");
  const auto in1Key = findKeyByDisplayName(extracted, "in[1]");
  const auto q0Key = findKeyByDisplayName(extracted, "ff0.Q[0]");
  const auto q1Key = findKeyByDisplayName(extracted, "ff0.Q[1]");

  auto* q0Expr = extracted.nextStateExprByStateKey.at(q0Key);
  auto* q1Expr = extracted.nextStateExprByStateKey.at(q1Key);
  EXPECT_TRUE(q0Expr->evaluate({{extracted.inputVarByKey.at(in0Key), true},
                                {extracted.inputVarByKey.at(in1Key), false}}));
  EXPECT_FALSE(q1Expr->evaluate({{extracted.inputVarByKey.at(in0Key), true},
                                 {extracted.inputVarByKey.at(in1Key), false}}));
  EXPECT_FALSE(q0Expr->evaluate({{extracted.inputVarByKey.at(in0Key), false},
                                 {extracted.inputVarByKey.at(in1Key), true}}));
  EXPECT_TRUE(q1Expr->evaluate({{extracted.inputVarByKey.at(in0Key), false},
                                {extracted.inputVarByKey.at(in1Key), true}}));
}

// keplertech/kepler-formal#278: a primitive modeled with
// setSequentialModelFromParameters selects its sequential model per instance.
// Extraction must resolve it from the instance; the primitive alone throws.
TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractResolvesParameterizedModelPerInstance) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));

  auto* model =
      SNLDesign::create(primitives, SNLDesign::Type::Primitive, NLName("PDFF"));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  SNLDesignModeling::addInputsToClockArcs({data}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  auto* edge = SNLParameter::create(
      model, NLName("EDGE"), SNLParameter::Type::Binary, "0");

  SNLDesignModeling::SequentialModelTable table;
  for (const uint64_t edgeValue : {uint64_t{0}, uint64_t{1}}) {
    SNLDesignModeling::SequentialModel entry;
    entry.clockedOn = makeSequentialTermExpression(clock);
    if (edgeValue == 1) {
      entry.clockedOn.root =
          entry.clockedOn.addOperation(Operator::Not, {entry.clockedOn.root});
    }
    SNLDesignModeling::SequentialState state;
    state.nextState = makeSequentialTermExpression(data);
    entry.states.push_back(std::move(state));
    entry.outputs.push_back({output, makeSequentialStateExpression(0)});
    table.emplace(std::vector<uint64_t>{edgeValue}, std::move(entry));
  }
  SNLDesignModeling::setSequentialModelFromParameters(model, {"EDGE"}, table);
  EXPECT_ANY_THROW(SNLDesignModeling::getSequentialModel(model));

  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName("top"));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topPos =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_pos"));
  auto* topNeg =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_neg"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netPos = SNLScalarNet::create(top, NLName("net_pos"));
  auto* netNeg = SNLScalarNet::create(top, NLName("net_neg"));
  topIn->setNet(netIn);
  topClock->setNet(netClock);
  topPos->setNet(netPos);
  topNeg->setNet(netNeg);

  // ff_pos keeps the EDGE default (0); ff_neg overrides it to 1.
  auto* ffPos = SNLInstance::create(top, model, NLName("ff_pos"));
  auto* ffNeg = SNLInstance::create(top, model, NLName("ff_neg"));
  SNLInstParameter::create(ffNeg, edge, "1");
  for (const auto& [ff, netQ] :
       {std::pair{ffPos, netPos}, std::pair{ffNeg, netNeg}}) {
    ff->getInstTerm(data)->setNet(netIn);
    ff->getInstTerm(clock)->setNet(netClock);
    ff->getInstTerm(output)->setNet(netQ);
  }

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.skippedStateBits.empty());
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  ASSERT_EQ(extracted.stateBits.size(), 2u);
  const auto posKey = findKeyByDisplayName(extracted, "ff_pos.Q[0]");
  const auto negKey = findKeyByDisplayName(extracted, "ff_neg.Q[0]");
  ASSERT_NE(
      extracted.clockEventByStateKey.find(posKey),
      extracted.clockEventByStateKey.end());
  ASSERT_NE(
      extracted.clockEventByStateKey.find(negKey),
      extracted.clockEventByStateKey.end());
  EXPECT_EQ(extracted.clockEventByStateKey.at(posKey).phase, ClockPhase::Pos);
  EXPECT_EQ(extracted.clockEventByStateKey.at(negKey).phase, ClockPhase::Neg);

  const auto inVar =
      extracted.inputVarByKey.at(findKeyByDisplayName(extracted, "in[0]"));
  for (const auto& key : {posKey, negKey}) {
    auto* next = extracted.nextStateExprByStateKey.at(key);
    EXPECT_TRUE(next->evaluate({{inVar, true}}));
    EXPECT_FALSE(next->evaluate({{inVar, false}}));
  }
}

// keplertech/kepler-formal#280: a primitive modeled with
// setSequentialModelFromParameters declares its timing arcs once, while the
// selected model may not read every arc input. Such an input (a disabled
// load enable here) is unused by that instance, not an unsupported update pin.
TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsPinsUnusedByParameterizedModel) {
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));

  auto* model =
      SNLDesign::create(primitives, SNLDesign::Type::Primitive, NLName("DFFE"));
  auto* data =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("D"));
  auto* clock =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("CK"));
  auto* enable =
      SNLScalarTerm::create(model, SNLTerm::Direction::Input, NLName("EN"));
  auto* output =
      SNLScalarTerm::create(model, SNLTerm::Direction::Output, NLName("Q"));
  // EN has an input-to-clock arc whatever the selected model.
  SNLDesignModeling::addInputsToClockArcs({data, enable}, clock);
  SNLDesignModeling::addClockToOutputsArcs(clock, {output});
  auto* useEnable = SNLParameter::create(
      model, NLName("USE_EN"), SNLParameter::Type::Binary, "0");

  SNLDesignModeling::SequentialModelTable table;
  {
    // USE_EN = 0: Q loads D on every edge; EN is not read.
    SNLDesignModeling::SequentialModel entry;
    entry.clockedOn = makeSequentialTermExpression(clock);
    SNLDesignModeling::SequentialState state;
    state.nextState = makeSequentialTermExpression(data);
    entry.states.push_back(std::move(state));
    entry.outputs.push_back({output, makeSequentialStateExpression(0)});
    table.emplace(std::vector<uint64_t>{0}, std::move(entry));
  }
  {
    // USE_EN = 1: Q loads D when EN is high, else keeps its value.
    SNLDesignModeling::SequentialModel entry;
    entry.clockedOn = makeSequentialTermExpression(clock);
    SNLDesignModeling::SequentialState state;
    auto& next = state.nextState;
    const auto en = next.addTerm(enable);
    const auto d = next.addTerm(data);
    const auto iq = next.addState(0);
    const auto notEn = next.addOperation(Operator::Not, {en});
    const auto load = next.addOperation(Operator::And, {en, d});
    const auto hold = next.addOperation(Operator::And, {notEn, iq});
    next.root = next.addOperation(Operator::Or, {load, hold});
    entry.states.push_back(std::move(state));
    entry.outputs.push_back({output, makeSequentialStateExpression(0)});
    table.emplace(std::vector<uint64_t>{1}, std::move(entry));
  }
  SNLDesignModeling::setSequentialModelFromParameters(model, {"USE_EN"}, table);
  ASSERT_TRUE(SNLDesignModeling::hasSequentialModelFromParameters(model));

  auto* top =
      SNLDesign::create(library, SNLDesign::Type::Standard, NLName("top"));
  auto* topIn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("in"));
  auto* topEn =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("en"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topPlain = SNLScalarTerm::create(
      top, SNLTerm::Direction::Output, NLName("out_plain"));
  auto* topOpen =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_open"));
  auto* topEnabled =
      SNLScalarTerm::create(top, SNLTerm::Direction::Output, NLName("out_en"));
  auto* netIn = SNLScalarNet::create(top, NLName("net_in"));
  auto* netEn = SNLScalarNet::create(top, NLName("net_en"));
  auto* netClock = SNLScalarNet::create(top, NLName("net_clk"));
  auto* netPlain = SNLScalarNet::create(top, NLName("net_plain"));
  auto* netOpen = SNLScalarNet::create(top, NLName("net_open"));
  auto* netEnabled = SNLScalarNet::create(top, NLName("net_enabled"));
  topIn->setNet(netIn);
  topEn->setNet(netEn);
  topClock->setNet(netClock);
  topPlain->setNet(netPlain);
  topOpen->setNet(netOpen);
  topEnabled->setNet(netEnabled);

  // ff_plain: USE_EN default (0), EN driven but unused by the selected model.
  // ff_open: USE_EN default (0), EN left unconnected.
  // ff_en: USE_EN = 1, EN read by the selected model.
  auto* ffPlain = SNLInstance::create(top, model, NLName("ff_plain"));
  auto* ffOpen = SNLInstance::create(top, model, NLName("ff_open"));
  auto* ffEnabled = SNLInstance::create(top, model, NLName("ff_en"));
  SNLInstParameter::create(ffEnabled, useEnable, "1");
  for (const auto& [ff, netQ] : {std::pair{ffPlain, netPlain},
                                 std::pair{ffOpen, netOpen},
                                 std::pair{ffEnabled, netEnabled}}) {
    ff->getInstTerm(data)->setNet(netIn);
    ff->getInstTerm(clock)->setNet(netClock);
    ff->getInstTerm(output)->setNet(netQ);
  }
  ffPlain->getInstTerm(enable)->setNet(netEn);
  ffEnabled->getInstTerm(enable)->setNet(netEn);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.skippedStateBits.empty());
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  ASSERT_EQ(extracted.stateBits.size(), 3u);

  const auto inVar =
      extracted.inputVarByKey.at(findKeyByDisplayName(extracted, "in[0]"));
  const auto enVar =
      extracted.inputVarByKey.at(findKeyByDisplayName(extracted, "en[0]"));
  for (const char* name : {"ff_plain.Q[0]", "ff_open.Q[0]"}) {
    auto* next = extracted.nextStateExprByStateKey.at(
        findKeyByDisplayName(extracted, name));
    // EN plays no part: the next state is D for both EN values.
    EXPECT_TRUE(next->evaluate({{inVar, true}, {enVar, false}}));
    EXPECT_FALSE(next->evaluate({{inVar, false}, {enVar, true}}));
  }
  const auto enabledKey = findKeyByDisplayName(extracted, "ff_en.Q[0]");
  const auto enabledStateVar = extracted.inputVarByKey.at(enabledKey);
  auto* enabledNext = extracted.nextStateExprByStateKey.at(enabledKey);
  // EN high loads D; EN low holds the state.
  EXPECT_TRUE(enabledNext->evaluate(
      {{inVar, true}, {enVar, true}, {enabledStateVar, false}}));
  EXPECT_FALSE(enabledNext->evaluate(
      {{inVar, false}, {enVar, true}, {enabledStateVar, true}}));
  EXPECT_TRUE(enabledNext->evaluate(
      {{inVar, false}, {enVar, false}, {enabledStateVar, true}}));
  EXPECT_FALSE(enabledNext->evaluate(
      {{inVar, true}, {enVar, false}, {enabledStateVar, false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractClassifiesNegativeEdgePrimitiveClock) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createPosToNegSameDomainTop(library, "top");

  const auto extracted = SequentialDesignModel::extract(top);

  const auto posKey = findKeyByDisplayName(extracted, "ff_pos.Q[0]");
  const auto negKey = findKeyByDisplayName(extracted, "ff_neg.Q[0]");
  ASSERT_NE(
      extracted.clockEventByStateKey.find(posKey),
      extracted.clockEventByStateKey.end());
  ASSERT_NE(
      extracted.clockEventByStateKey.find(negKey),
      extracted.clockEventByStateKey.end());
  EXPECT_EQ(extracted.clockEventByStateKey.at(posKey).phase, ClockPhase::Pos);
  EXPECT_EQ(extracted.clockEventByStateKey.at(negKey).phase, ClockPhase::Neg);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractComposesPosedgeBeforeNegedgeSameDomain) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createPosToNegSameDomainTop(library, "top");

  const auto extracted = SequentialDesignModel::extract(top);

  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto posKey = findKeyByDisplayName(extracted, "ff_pos.Q[0]");
  const auto negKey = findKeyByDisplayName(extracted, "ff_neg.Q[0]");
  auto* negNext = extracted.nextStateExprByStateKey.at(negKey);

  EXPECT_TRUE(negNext->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(posKey), false},
       {extracted.inputVarByKey.at(negKey), false}}));
  EXPECT_FALSE(negNext->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(posKey), true},
       {extracted.inputVarByKey.at(negKey), true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractClassifiesInvertedClockTreePhase) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createInvertedClockDffTop(library, "top", invModel);

  const auto extracted = SequentialDesignModel::extract(top);

  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(
      extracted.clockEventByStateKey.find(stateKey),
      extracted.clockEventByStateKey.end());
  EXPECT_EQ(extracted.clockEventByStateKey.at(stateKey).phase, ClockPhase::Neg);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractClassifiesNamedClockTreeInverterPhase) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createInvertedClockDffTop(
      library, "top", invModel, "clkinv_leaf_0");

  const auto extracted = SequentialDesignModel::extract(top);

  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(
      extracted.clockEventByStateKey.find(stateKey),
      extracted.clockEventByStateKey.end());
  EXPECT_EQ(extracted.clockEventByStateKey.at(stateKey).phase, ClockPhase::Neg);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsOutputConeSpanningClockDomains) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  auto* top = createMultiClockDomainOutputTop(library, "top", andModel);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 1u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 0u);
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  const auto outputKey = findKeyByDisplayName(extracted, "out[0]");
  const auto skipIt = extracted.connectivitySkipInfoByKey.find(outputKey);
  ASSERT_NE(skipIt, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::MultiClockDomain);

  auto strategy = makeBinaryExtractedSecStrategy();
  const auto result = strategy.runExtractedModels(extracted, extracted, 1);
  EXPECT_EQ(result.coveredOutputs, 0u);
  EXPECT_EQ(result.totalOutputs, 1u);
  ASSERT_EQ(result.multiClockDomainSkippedOutputs.size(), 1u);
  EXPECT_NE(
      result.multiClockDomainSkippedOutputs.front().find("multi-clock-domain"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReadsClockEdgesAcrossDomains) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  auto* top = createMultiClockDomainOutputTop(library, "top", andModel);

  const auto extracted = SequentialDesignModel::extract(top, {}, 0, true);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 1u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  EXPECT_EQ(extracted.clockEdgeInputs.size(), 2u);
  // The model where every step is an edge of all clocks skips the output.
  ASSERT_NE(extracted.withoutClockEdges, nullptr);
  EXPECT_TRUE(extracted.withoutClockEdges->clockEdgeInputs.empty());
  EXPECT_EQ(extracted.withoutClockEdges->coveredObservedOutputCount(), 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReadsClockLevelsForFallingEdgeState) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  ClockDomainTop builder(library, "top");
  auto* rising = builder.flop("ff_a", builder.input("in_a"), builder.clockA());
  auto* falling =
      builder.flop("ff_b", builder.input("in_b"), builder.clockB(), true);
  auto* netOut = SNLScalarNet::create(builder.top(), NLName("net_out"));
  auto* andInst =
      SNLInstance::create(builder.top(), andModel, NLName("and_domains"));
  andInst->getInstTerm(andModel->getScalarTerm(NLName("A")))->setNet(rising);
  andInst->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(falling);
  andInst->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(netOut);
  builder.output("out", netOut);

  const auto extracted =
      SequentialDesignModel::extract(builder.top(), {}, 0, true);

  // b_clk has a register on its falling edge: its input is its level, and a
  // register holds the level of the step before, low before the first step.
  EXPECT_EQ(extracted.clockEdgeInputs.size(), 2u);
  ASSERT_EQ(extracted.clockLevelInputs.size(), 1u);
  EXPECT_EQ(extracted.clockLevelInputs.front(),
            findKeyByDisplayName(extracted, "b_clk[0]"));
  const auto startIt = extracted.initialStateValueByKey.find(
      SequentialDesignModel::clockLevelStateKey(
          extracted.clockLevelInputs.front()));
  ASSERT_NE(startIt, extracted.initialStateValueByKey.end());
  EXPECT_FALSE(startIt->second);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  // The model where every step is an edge of all clocks skips the output.
  ASSERT_NE(extracted.withoutClockEdges, nullptr);
  EXPECT_TRUE(extracted.withoutClockEdges->clockLevelInputs.empty());
  EXPECT_EQ(extracted.withoutClockEdges->coveredObservedOutputCount(), 0u);
  const auto skipIt = extracted.withoutClockEdges->connectivitySkipInfoByKey
                          .find(findKeyByDisplayName(extracted, "out[0]"));
  ASSERT_NE(skipIt,
            extracted.withoutClockEdges->connectivitySkipInfoByKey.end());
  EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::MultiClockDomain);
}

namespace {

// `out` is a register on the falling edge of b_clk and `out2` reads it on
// a_clk.
enum class FallingEdgeVariant {
  // The register samples one on the rising edge of b_clk.
  Plain,
  // The same through two inverters.
  DoubleInverted,
  // The register samples `in` itself.
  WithoutRisingEdgeRegister,
};

SNLDesign* createFallingEdgeCrossingTop(NLLibrary* library,
                                        const std::string& name,
                                        SNLDesign* invModel,
                                        FallingEdgeVariant variant) {
  ClockDomainTop top(library, name);
  auto* data = top.input("in");
  if (variant != FallingEdgeVariant::WithoutRisingEdgeRegister) {
    data = top.flop("ff_r", data, top.clockB());
  }
  if (variant == FallingEdgeVariant::DoubleInverted) {
    data = top.gate(invModel, "inv1", top.gate(invModel, "inv0", data));
  }
  auto* falling = top.flop("ff_f", data, top.clockB(), true);
  top.output("out", falling);
  top.output("out2", top.flop("ff_x", falling, top.clockA()));
  return top.top();
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       FallingEdgeClockCrossingIsProvedForEveryOrderOfEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeCrossingTop(library, "top0", invModel,
                                            FallingEdgeVariant::Plain);
  auto* top1 = createFallingEdgeCrossingTop(
      library, "top1", invModel, FallingEdgeVariant::DoubleInverted);

  for (const auto engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    SequentialEquivalenceStrategy strategy(
        top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
        SecEncoding::DualRailSteady);
    const auto result = strategy.run(8);
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent)
        << result.reason;
    EXPECT_EQ(result.coveredOutputs, 2u);
    EXPECT_EQ(result.totalOutputs, 2u);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       FallingEdgeClockCrossingFindsDifferenceBetweenEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createFallingEdgeCrossingTop(library, "top0", invModel,
                                            FallingEdgeVariant::Plain);
  auto* top1 = createFallingEdgeCrossingTop(
      library, "top1", invModel,
      FallingEdgeVariant::WithoutRisingEdgeRegister);

  // Different when `in` changes between a rising edge of b_clk and the
  // falling edge after it.
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  strategy.setWaveform(true);
  const auto result = strategy.run(8);
  ASSERT_EQ(result.status, SequentialEquivalenceStatus::Different);
  EXPECT_NE(result.waveform.find("is shown with its levels"),
            std::string::npos)
      << result.waveform;
  // b_clk is low before the first step in the case that finds it, and a_clk
  // still rises only in the steps that have its edge.
  EXPECT_NE(result.testbench.find("  logic b_clk = 1'b0;\n"), std::string::npos)
      << result.testbench;
  EXPECT_EQ(result.testbench.find("always"), std::string::npos)
      << result.testbench;
  // The replay moves b_clk at the time that samples a step, exactly in the
  // steps where the trace changes its level.
  ASSERT_TRUE(result.witness.has_value());
  std::map<size_t, bool> levelByStep;
  for (const auto& frame : result.witness->inputTrace) {
    for (const auto& assignment : frame.assignments) {
      if (assignment.signal == "b_clk[0]") {
        levelByStep[frame.frame] = assignment.value;
      }
    }
  }
  std::map<size_t, bool> expectedMoves;
  bool level = false;
  for (size_t step = 0; step <= result.bound; ++step) {
    const auto it = levelByStep.find(step);
    const bool now = it != levelByStep.end() && it->second;
    if (now != level) {
      expectedMoves.emplace(waveformSampleTime(step), now);
      level = now;
    }
  }
  std::map<size_t, bool> moves;
  size_t now = 0;
  std::istringstream lines(result.testbench);
  for (std::string line; std::getline(lines, line);) {
    if (line.rfind("    #", 0) == 0) {
      now += std::stoul(line.substr(5));
    } else if (line.rfind("    b_clk = 1'b", 0) == 0) {
      moves.emplace(now, line == "    b_clk = 1'b1;");
    }
  }
  EXPECT_GE(expectedMoves.size(), 2u);
  EXPECT_EQ(moves, expectedMoves) << result.testbench;

  for (const auto engine : {SecEngine::KInduction, SecEngine::Imc}) {
    SequentialEquivalenceStrategy other(
        top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
        SecEncoding::DualRailSteady);
    EXPECT_EQ(other.run(8).status, SequentialEquivalenceStatus::Different);
  }
}

namespace {

// Registers on both edges of a_clk: `ff_r` on the rising edge and `ff_f` on
// the falling edge. `out2` is `ff_f` and `out3` is `ff_r`.
enum class TwoEdgeVariant {
  // `ff_f` samples `ff_r`; `out` is `ff_r & !ff_f`: 1 only from a rising edge
  // that sets `ff_r` to the falling edge after it.
  Plain,
  // The same with `ff_r` through two inverters.
  DoubleInverted,
  // `out` is `ff_r & !ff_r`, always 0.
  WithoutPulse,
  // `ff_f` samples `in` itself.
  SamplesInput,
};

SNLDesign* createTwoEdgeTop(NLLibrary* library, const std::string& name,
                            SNLDesign* invModel, SNLDesign* andModel,
                            TwoEdgeVariant variant) {
  ClockDomainTop top(library, name);
  top.input("rst");
  auto* in = top.input("in");
  auto* rising = top.flop("ff_r", in, top.clockA());
  auto* data = variant == TwoEdgeVariant::SamplesInput ? in : rising;
  if (variant == TwoEdgeVariant::DoubleInverted) {
    data = top.gate(invModel, "inv1", top.gate(invModel, "inv0", data));
  }
  auto* falling = top.flop("ff_f", data, top.clockA(), true);
  auto* inverted = top.gate(
      invModel, "inv_f",
      variant == TwoEdgeVariant::WithoutPulse ? rising : falling);
  top.output("out", top.instance(andModel, "pulse",
                                 {{"A", rising}, {"B", inverted}}, "Y"));
  top.output("out2", falling);
  top.output("out3", rising);
  return top.top();
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       OneClockWithFallingEdgeStateGivesItsLevelInEveryStep) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  const auto extracted = SequentialDesignModel::extract(
      createTwoEdgeTop(library, "top", createInvModel(primitives),
                       createAnd2Model(primitives), TwoEdgeVariant::Plain),
      {}, 0, true);

  // No cone reads two clocks, but a_clk has a register on its falling edge:
  // its input is its level, so each of its edges is a step.
  ASSERT_EQ(extracted.clockLevelInputs.size(), 1u);
  EXPECT_EQ(extracted.clockLevelInputs.front(),
            findKeyByDisplayName(extracted, "a_clk[0]"));
  EXPECT_EQ(extracted.clockEdgeInputs, extracted.clockLevelInputs);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 3u);
  ASSERT_EQ(extracted.fallingEdgeStateKeys.size(), 1u);
  EXPECT_EQ(extracted.fallingEdgeStateKeys.front(),
            findKeyByDisplayName(extracted, "ff_f.Q[0]"));

  // Where every step is an edge of all clocks, that register is left out
  // with the outputs that read it, and the rest of the model stays.
  ASSERT_NE(extracted.withoutClockEdges, nullptr);
  EXPECT_EQ(extracted.withoutClockEdges->coveredObservedOutputCount(), 3u);
  const auto rising = extracted.withoutClockEdges->withoutFallingEdgeState();
  EXPECT_EQ(rising.coveredObservedOutputCount(), 1u);
  EXPECT_EQ(rising.skippedObservedOutputs.size(), 2u);
  EXPECT_EQ(rising.stateBits.size(), 1u);
  for (const char* output : {"out[0]", "out2[0]"}) {
    const auto skipIt = rising.connectivitySkipInfoByKey.find(
        findKeyByDisplayName(extracted, output));
    ASSERT_NE(skipIt, rising.connectivitySkipInfoByKey.end()) << output;
    EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::ClockEdge);
  }
  EXPECT_FALSE(rising.hasUnsupportedFeatures());
}

TEST_F(SequentialEquivalenceStrategyTests,
       RegistersOnBothEdgesOfOneClockAreProvedEdgeByEdge) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  auto* top0 = createTwoEdgeTop(library, "top0", invModel, andModel,
                                TwoEdgeVariant::Plain);
  auto* top1 = createTwoEdgeTop(library, "top1", invModel, andModel,
                                TwoEdgeVariant::DoubleInverted);

  for (const auto engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    SequentialEquivalenceStrategy strategy(
        top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
        SecEncoding::DualRailSteady);
    const auto result = strategy.run(8);
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent)
        << result.reason;
    EXPECT_EQ(result.coveredOutputs, 3u);
    EXPECT_EQ(result.totalOutputs, 3u);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       DifferenceBetweenTheEdgesOfOneClockIsFound) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  auto* top0 = createTwoEdgeTop(library, "top0", invModel, andModel,
                                TwoEdgeVariant::Plain);
  // `out` of the first design is 1 only from a rising edge to the falling
  // edge after it, and the two `ff_f` differ only when `in` changes between
  // those edges: a step that holds both edges shows neither.
  size_t index = 1;
  for (const auto variant :
       {TwoEdgeVariant::WithoutPulse, TwoEdgeVariant::SamplesInput}) {
    auto* top1 = createTwoEdgeTop(library, "top" + std::to_string(index++),
                                  invModel, andModel, variant);
    for (const auto engine :
         {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
      SCOPED_TRACE(testing::Message() << "design " << index << " engine "
                                      << static_cast<int>(engine));
      SequentialEquivalenceStrategy strategy(
          top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
          SecEncoding::DualRailSteady);
      const auto result = strategy.run(8);
      EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different)
          << result.reason;
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       RegisterOnAFallingEdgeIsNotComparedWithOneOnTheRisingEdge) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  // `out` is a register on a_clk, on the rising edge in one design and on
  // the falling edge in the other; `out3` is the same register in both.
  const auto build = [&](const std::string& name, bool falling) {
    ClockDomainTop top(library, name);
    top.output("out", top.flop("ff", top.input("in"), top.clockA(), falling));
    top.output("out3", top.flop("ff_r", top.input("in2"), top.clockA()));
    return top.top();
  };
  auto* top0 = build("top0", false);
  auto* top1 = build("top1", true);

  for (const auto engine :
       {SecEngine::Pdr, SecEngine::KInduction, SecEngine::Imc}) {
    for (const auto encoding :
         {SecEncoding::DualRailSteady, SecEncoding::Binary}) {
      SCOPED_TRACE(testing::Message()
                   << "engine " << static_cast<int>(engine) << " encoding "
                   << static_cast<int>(encoding));
      SequentialEquivalenceStrategy strategy(
          top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
          encoding);
      const auto result = strategy.run(8);
      // Only the first design has no step for a falling edge, so both are
      // compared with every step an edge of all clocks, without `out`.
      EXPECT_NE(result.status, SequentialEquivalenceStatus::Equivalent);
      EXPECT_LE(result.coveredOutputs, 1u);
      EXPECT_EQ(result.totalOutputs, 2u);
      if (encoding == SecEncoding::Binary) {
        // The binary encoding may leave `out3` out as well: its register has
        // no reset value.
        continue;
      }
      EXPECT_TRUE(std::any_of(
          result.skippedObservedOutputs.begin(),
          result.skippedObservedOutputs.end(), [](const std::string& skipped) {
            return skipped.rfind("out[0]: design1 clock-edge connectivity",
                                 0) == 0;
          }));
      if (engine == SecEngine::Imc) {
        // This engine proves no output of a register with no reset value
        // where every step is an edge of all clocks.
        continue;
      }
      EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved)
          << result.reason;
      EXPECT_EQ(result.coveredOutputs, 1u);
      EXPECT_EQ(result.skippedObservedOutputs.size(), 1u);
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       DeclaredResetLeavesFallingEdgeRegistersOut) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  // A declared reset takes every step as an edge of all clocks, so the
  // register on the falling edge and the two outputs that read it are left
  // out in both designs.
  SequentialEquivalenceStrategy strategy(
      createTwoEdgeTop(library, "top0", invModel, andModel,
                       TwoEdgeVariant::Plain),
      createTwoEdgeTop(library, "top1", invModel, andModel,
                       TwoEdgeVariant::DoubleInverted),
      KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady, SecResetSpec{2, {{"rst", true}}});
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved)
      << result.reason;
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.skippedObservedOutputs.size(), 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ClockStartingHighIsACaseOfItsOwn) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto model0 = SequentialDesignModel::extract(
      createFallingEdgeCrossingTop(library, "top0", invModel,
                                   FallingEdgeVariant::Plain),
      {}, 0, true);
  auto model1 = SequentialDesignModel::extract(
      createFallingEdgeCrossingTop(library, "top1", invModel,
                                   FallingEdgeVariant::Plain),
      {}, 0, true);
  // `ff_r` starts at 1 in design0. With b_clk low before the first step its
  // rising edge loads `ff_r` before `ff_f` reads it, so the start value of
  // `ff_r` never shows. With b_clk high the falling edge can come first, and
  // `ff_f` then shows that start value.
  const auto start = [](SequentialDesignModel& model, bool ffR) {
    model.initialStateValueByKey[findKeyByDisplayName(model, "ff_r.Q[0]")] =
        ffR;
    model.initialStateValueByKey[findKeyByDisplayName(model, "ff_f.Q[0]")] =
        false;
    model.initialStateValueByKey[findKeyByDisplayName(model, "ff_x.Q[0]")] =
        false;
  };
  SequentialEquivalenceStrategy strategy(
      nullptr, nullptr, KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr, SecEncoding::DualRailSteady);
  start(model0, true);
  start(model1, true);
  const auto same = strategy.runExtractedModels(model0, model1, 8);
  EXPECT_EQ(same.status, SequentialEquivalenceStatus::Equivalent)
      << same.reason;
  start(model1, false);
  const auto result = strategy.runExtractedModels(model0, model1, 8);
  ASSERT_EQ(result.status, SequentialEquivalenceStatus::Different);
  // The falling edge is in the first step: b_clk is low in it.
  EXPECT_EQ(result.bound, 1u);
  ASSERT_TRUE(result.witness.has_value());
  for (const auto& frame : result.witness->inputTrace) {
    for (const auto& assignment : frame.assignments) {
      if (frame.frame == 0 && assignment.signal == "b_clk[0]") {
        EXPECT_FALSE(assignment.value);
      }
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       ClockCrossingIsProvedForEveryOrderOfEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createClockCrossingTop(library, "top0", invModel,
                                      CrossingVariant::Plain);
  auto* top1 = createClockCrossingTop(library, "top1", invModel,
                                      CrossingVariant::DoubleInverted);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.totalOutputs, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ClockCrossingFindsDifferenceInOrderOfEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createClockCrossingTop(library, "top0", invModel,
                                      CrossingVariant::Plain);
  auto* top1 = createClockCrossingTop(library, "top1", invModel,
                                      CrossingVariant::ResampledOnB);

  // Equal when both clocks always have their edges together; an edge of
  // a_clk alone tells them apart.
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  strategy.setWaveform(true);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
  // The trace chooses the edges: the clocks rise where it says, in the
  // waveform and in the replay.
  EXPECT_NE(result.waveform.find("a clock rises only in the steps that have "
                                 "its edge"),
            std::string::npos)
      << result.waveform;
  EXPECT_NE(result.testbench.find("  logic a_clk = 1'b0;\n"), std::string::npos)
      << result.testbench;
  EXPECT_NE(result.testbench.find("    a_clk = 1'b1;\n"), std::string::npos)
      << result.testbench;
  EXPECT_EQ(result.testbench.find("always"), std::string::npos)
      << result.testbench;
  // The replay raises a_clk at the time that samples a step exactly in the
  // steps where the trace gives it an edge.
  ASSERT_TRUE(result.witness.has_value());
  std::set<size_t> edgeTimes;
  for (const auto& frame : result.witness->inputTrace) {
    for (const auto& assignment : frame.assignments) {
      if (assignment.signal == "a_clk[0]" && assignment.value) {
        edgeTimes.insert(waveformSampleTime(frame.frame));
      }
    }
  }
  std::set<size_t> riseTimes;
  size_t now = 0;
  std::istringstream lines(result.testbench);
  for (std::string line; std::getline(lines, line);) {
    if (line.rfind("    #", 0) == 0) {
      now += std::stoul(line.substr(5));
    } else if (line == "    a_clk = 1'b1;") {
      riseTimes.insert(now);
    }
  }
  EXPECT_FALSE(edgeTimes.empty());
  EXPECT_EQ(riseTimes, edgeTimes) << result.testbench;

  SequentialEquivalenceStrategy imc(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Imc,
      SecEncoding::DualRailSteady);
  EXPECT_EQ(imc.run(8).status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ClockEdgeModelsThatDifferTakeEveryStepAsAnEdgeOfAllClocks) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  // Both designs have `out3`, a register on a_clk. Only design0 has a cone
  // that reads two domains, so only design0 reads clock edges.
  const auto build = [&](const std::string& name, bool crossing) {
    ClockDomainTop top(library, name);
    auto* in = top.input("in");
    top.output("out3", top.flop("ff_z", top.input("in3"), top.clockA()));
    top.output("out", top.flop("ff_b",
                               top.flop("ff_a", in, crossing ? top.clockA()
                                                             : top.clockB()),
                               top.clockB()));
    top.output("out4", top.gate(invModel, "inv", in));
    return top.top();
  };
  auto* top0 = build("top0", true);
  auto* top1 = build("top1", false);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  // `out` crosses domains in design0 and is skipped, as without clock edges.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.totalOutputs, 3u);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.multiClockDomainSkippedOutputs.size(), 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MemoryWrittenOnOneClockAndReadOnAnotherIsProved) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createMemoryCrossingTop(library, "top0", invModel,
                                       MemoryCrossingVariant::Plain);
  auto* top1 = createMemoryCrossingTop(library, "top1", invModel,
                                       MemoryCrossingVariant::DoubleInverted);

  const auto extracted = SequentialDesignModel::extract(top0, {}, 0, true);
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.clockEdgeInputs.size(), 2u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 2u);

  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.totalOutputs, 2u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MemoryWrittenOnTheOtherClockIsFoundDifferent) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createMemoryCrossingTop(library, "top0", invModel,
                                       MemoryCrossingVariant::Plain);
  auto* top1 = createMemoryCrossingTop(library, "top1", invModel,
                                       MemoryCrossingVariant::WrittenOnB);

  // A write on an edge of a_clk alone tells them apart.
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReadsNoClockEdgesThroughAClockGate) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  // `a_clk & en`: `en` can rise while a_clk is high and make an edge between
  // the edges of a_clk, whether it is an input or a register on a_clk, so no
  // step of the model is that edge. `out2` reads a register on a_clk.
  const auto build = [&](const std::string& name, bool enableFromInput) {
    ClockDomainTop builder(library, name);
    builder.output("out2",
                   builder.flop("ff_c", builder.input("in2"), builder.clockA()));
    auto* enable = builder.input("en");
    if (!enableFromInput) {
      enable = builder.flop("ff_en", enable, builder.clockA());
    }
    auto* gated = SNLScalarNet::create(builder.top(), NLName("net_gclk"));
    auto* gate =
        SNLInstance::create(builder.top(), andModel, NLName("clock_gate"));
    gate->getInstTerm(andModel->getScalarTerm(NLName("A")))
        ->setNet(builder.clockA());
    gate->getInstTerm(andModel->getScalarTerm(NLName("B")))->setNet(enable);
    gate->getInstTerm(andModel->getScalarTerm(NLName("Y")))->setNet(gated);
    builder.output("out",
                   builder.flop("ff_b",
                                builder.flop("ff_a", builder.input("in"), gated),
                                builder.clockB()));
    return builder.top();
  };

  const auto fromInput =
      SequentialDesignModel::extract(build("top0", true), {}, 0, true);
  EXPECT_TRUE(fromInput.clockEdgeInputs.empty());

  // The gate of a register on a_clk keeps `ff_a` in the domain of a_clk, so
  // `out` reads two domains.
  const auto fromState =
      SequentialDesignModel::extract(build("top1", false), {}, 0, true);
  EXPECT_TRUE(fromState.clockEdgeInputs.empty());
  EXPECT_EQ(fromState.coveredObservedOutputCount(), 1u);
  const auto skipIt = fromState.connectivitySkipInfoByKey.find(
      findKeyByDisplayName(fromState, "out[0]"));
  ASSERT_NE(skipIt, fromState.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::MultiClockDomain);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MemoryWriteClockIsADomainWithoutClockEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  // With the clock edges in the model every output is covered, a_clk by
  // its levels for the falling-edge register. In the model without them `out`
  // reads, on b_clk, a memory written on a_clk, a cone of two domains.
  const auto extracted = SequentialDesignModel::extract(
      createMemoryCrossingTop(library, "top", invModel,
                              MemoryCrossingVariant::WithFallingEdgeRegister),
      {}, 0, true);
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.clockLevelInputs.size(), 1u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 3u);
  ASSERT_NE(extracted.withoutClockEdges, nullptr);
  const auto& without = *extracted.withoutClockEdges;
  EXPECT_TRUE(without.clockEdgeInputs.empty());
  EXPECT_EQ(without.coveredObservedOutputCount(), 1u);
  const auto skipIt = without.connectivitySkipInfoByKey.find(
      findKeyByDisplayName(without, "out[0]"));
  ASSERT_NE(skipIt, without.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::MultiClockDomain);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MemoryWithARegisteredReadKeepsClockEdgesOut) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  // The frontend folds the read register on b_clk into the memory written on
  // a_clk; the model reads the words directly, so neither clock is known
  // for them.
  auto* top = loadSystemVerilogTopFromSource(library, "registered_read", R"(
module registered_read(input logic a_clk, input logic b_clk, input logic we,
                       input logic wa, input logic wd, input logic ra,
                       input logic in2, output logic out, output logic out2);
  logic mem [0:1];
  logic x;
  always_ff @(posedge a_clk) if (we) mem[wa] <= wd;
  always_ff @(posedge b_clk) out <= mem[ra];
  always_ff @(posedge a_clk) x <= in2;
  always_ff @(posedge b_clk) out2 <= x;
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top, {}, 0, true);
  EXPECT_TRUE(extracted.clockEdgeInputs.empty());
  const auto skipIt = extracted.connectivitySkipInfoByKey.find(
      findKeyByDisplayName(extracted, "out2[0]"));
  ASSERT_NE(skipIt, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skipIt->second.origin, ConnectivitySkipOrigin::MultiClockDomain);
}

enum class ClearKind { Asynchronous, Synchronous, GatedData };

// `ff_a` on a_clk is cleared by `rst` at once with an asynchronous clear, and
// at its next edge with a synchronous clear or an AND before D; `ff_b` on
// b_clk reads it.
SNLDesign* createClearedCrossingTop(NLLibrary* library,
                                    const std::string& name,
                                    ClearKind kind,
                                    SNLDesign* invModel,
                                    SNLDesign* andModel) {
  ClockDomainTop top(library, name);
  auto* in = top.input("in");
  auto* rst = top.input("rst");
  auto* a =
      kind == ClearKind::GatedData
          ? top.flop("ff_a",
                     top.instance(andModel, "and_rst",
                                  {{"A", in},
                                   {"B", top.gate(invModel, "inv_rst", rst)}},
                                  "Y"),
                     top.clockA())
          : top.instance(kind == ClearKind::Asynchronous ? NLDB0::getDFFR()
                                                         : NLDB0::getDFFSR(),
                         "ff_a", {{"C", top.clockA()}, {"D", in}, {"R", rst}},
                         "Q");
  top.output("out", top.flop("ff_b", a, top.clockB()));
  return top.top();
}

TEST_F(SequentialEquivalenceStrategyTests,
       OnlyAnAsynchronousClearActsBetweenEdgesOfItsClock) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  // The three are the same with every step an edge of a_clk; `ff_b` tells
  // the asynchronous clear apart when b_clk has an edge in between.
  const auto compare = [&](ClearKind kind0, ClearKind kind1,
                           const std::string& name) {
    SequentialEquivalenceStrategy strategy(
        createClearedCrossingTop(library, name + "0", kind0, invModel,
                                 andModel),
        createClearedCrossingTop(library, name + "1", kind1, invModel,
                                 andModel),
        KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
        SecEncoding::DualRailSteady);
    return strategy.run(8);
  };
  EXPECT_EQ(compare(ClearKind::Asynchronous, ClearKind::GatedData, "async")
                .status,
            SequentialEquivalenceStatus::Different);
  EXPECT_EQ(compare(ClearKind::Synchronous, ClearKind::Asynchronous, "mixed")
                .status,
            SequentialEquivalenceStatus::Different);
  const auto synchronous =
      compare(ClearKind::Synchronous, ClearKind::GatedData, "sync");
  EXPECT_EQ(synchronous.status, SequentialEquivalenceStatus::Equivalent)
      << synchronous.reason;
  EXPECT_EQ(synchronous.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       DeclaredResetTakesEveryStepAsAnEdgeOfAllClocks) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  // Both designs have edges of their own; the reset cycles load a register
  // only at an edge of its clock, so a declared reset keeps the previous
  // rule, and the crossing output is skipped.
  auto* top0 = createClearedCrossingTop(library, "top0", ClearKind::Synchronous,
                                        invModel, andModel);
  auto* top1 = createClearedCrossingTop(library, "top1", ClearKind::GatedData,
                                        invModel, andModel);
  EXPECT_FALSE(SequentialDesignModel::extract(top0, {}, 0, true)
                   .clockEdgeInputs.empty());
  SequentialEquivalenceStrategy strategy(
      top0, top1, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady, SecResetSpec{2, {{"rst", true}}});
  const auto result = strategy.run(8);
  EXPECT_EQ(result.coveredOutputs, 0u) << result.reason;
  EXPECT_EQ(result.multiClockDomainSkippedOutputs.size(), 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ComplementedRegisterKeepsItsValueBetweenEdges) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  // A register with a clear whose only output is the complement QN.
  auto* qnModel = SNLDesign::create(primitives, SNLDesign::Type::Primitive,
                                    NLName("DFFR_QN"));
  auto* d = SNLScalarTerm::create(qnModel, SNLTerm::Direction::Input,
                                  NLName("D"));
  auto* r = SNLScalarTerm::create(qnModel, SNLTerm::Direction::Input,
                                  NLName("R"));
  auto* ck = SNLScalarTerm::create(qnModel, SNLTerm::Direction::Input,
                                   NLName("CK"));
  auto* qn = SNLScalarTerm::create(qnModel, SNLTerm::Direction::Output,
                                   NLName("QN"));
  SNLDesignModeling::addInputsToClockArcs({d, r}, ck);
  SNLDesignModeling::addClockToOutputsArcs(ck, {qn});
  setSingleStateSequentialModel(qnModel, ck, d, {{qn, true}}, r);
  const auto build = [&](const std::string& name, bool complemented) {
    ClockDomainTop top(library, name);
    const std::vector<std::pair<std::string, SNLScalarNet*>> pins = {
        {complemented ? "CK" : "C", top.clockA()},
        {"D", top.input("in")},
        {"R", top.input("rst")}};
    auto* a = complemented
                  ? top.gate(invModel, "inv_qn",
                             top.instance(qnModel, "ff_a", pins, "QN"))
                  : top.instance(NLDB0::getDFFR(), "ff_a", pins, "Q");
    top.output("out", top.flop("ff_b", a, top.clockB()));
    return top.top();
  };

  SequentialEquivalenceStrategy strategy(
      build("top0", false), build("top1", true),
      KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent)
      << result.reason;
  EXPECT_EQ(result.coveredOutputs, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ClockEdgesTogetherAreAStepOfTheModel) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* andModel = createAnd2Model(primitives);
  // While `ld` is 1, `a` loads `x` on a_clk and `b` loads `y` on b_clk;
  // otherwise each takes the other. `s` and `t` keep `ld` on each clock.
  // With `ld` 0 an edge of one clock leaves `a` and `b` equal, and edges of
  // both together swap them. design1 shows `b` instead of `a` once both
  // clocks have seen `ld` at 0: different only with edges together.
  const auto build = [&](const std::string& name, bool showsB) {
    ClockDomainTop top(library, name);
    // Both inputs 0, as an AND of inverters.
    const auto neither = [&](const std::string& prefix, SNLScalarNet* a,
                             SNLScalarNet* b) {
      return top.instance(andModel, prefix + "_and",
                          {{"A", top.gate(invModel, prefix + "_inv_a", a)},
                           {"B", top.gate(invModel, prefix + "_inv_b", b)}},
                          "Y");
    };
    const auto mux = [&](const std::string& prefix, SNLScalarNet* select,
                         SNLScalarNet* whenOne, SNLScalarNet* whenZero,
                         SNLScalarNet* output = nullptr) {
      auto* one = top.instance(andModel, prefix + "_and1",
                               {{"A", select}, {"B", whenOne}}, "Y");
      auto* zero = top.instance(
          andModel, prefix + "_and0",
          {{"A", top.gate(invModel, prefix + "_inv", select)},
           {"B", whenZero}},
          "Y");
      return top.instance(invModel, prefix + "_or",
                          {{"A", neither(prefix, one, zero)}}, "Y", output);
    };
    auto* ld = top.input("ld");
    auto* nextA = SNLScalarNet::create(top.top(), NLName("net_next_a"));
    auto* nextB = SNLScalarNet::create(top.top(), NLName("net_next_b"));
    auto* a = top.flop("ff_a", nextA, top.clockA());
    auto* b = top.flop("ff_b", nextB, top.clockB());
    mux("mux_a", ld, top.input("x"), b, nextA);
    mux("mux_b", ld, top.input("y"), a, nextB);
    auto* bothZero = neither("seen", top.flop("ff_s", ld, top.clockA()),
                             top.flop("ff_t", ld, top.clockB()));
    top.output("out", showsB ? mux("mux_out", bothZero, b, a) : a);
    return top.top();
  };

  SequentialEquivalenceStrategy strategy(
      build("top0", false), build("top1", true),
      KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  const auto result = strategy.run(8);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different)
      << result.coveredOutputs << "/" << result.totalOutputs << " "
      << result.reason;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractModelsStructuredMemory) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createSinglePortMemoryModel(primitives, "MEM1P");
  auto* top = createSinglePortMemoryTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.stateBits.empty());
  EXPECT_FALSE(extracted.nextStateExprByStateKey.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractModelsConstantStructuredMemoryMask) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createSinglePortMemoryModel(primitives, "MEM_CONST_MASK");
  auto* top = createSinglePortMemoryTop(library, "top", model);
  auto* modelMask = model->getBusTerm(NLName("WMASK"));
  auto* memory = top->getInstance(NLName("mem0"));
  ASSERT_NE(modelMask, nullptr);
  ASSERT_NE(memory, nullptr);

  auto* constantOne = SNLScalarNet::create(top, NLName("mask_one"));
  constantOne->setType(SNLNet::Type::Assign1);
  for (int bit = 0; bit <= 3; ++bit) {
    memory->getInstTerm(modelMask->getBit(bit))->setNet(constantOne);
  }

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.stateBits.empty());
  EXPECT_FALSE(extracted.nextStateExprByStateKey.empty());
  EXPECT_EQ(extracted.observedOutputs.size(), 4u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractModelsImportedLibertyMemory) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = loadLibertyMemoryModel(
      primitives, "fakeram45_64x32.lib", "fakeram45_64x32");
  auto* top = createMirroredInstanceTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.stateBits.empty());
  EXPECT_FALSE(extracted.nextStateExprByStateKey.empty());
}

TEST_F(
    SequentialEquivalenceStrategyTests,
    StructuredMemoryDependencyBatchBuildsRealCva6PerfCounterReadAddressRoot) {
  const auto context = resolveCva6SourceContextForSecTests();
  if (!context.has_value()) {
    GTEST_SKIP()
        << "CVA6 source tree is not available for the real-source SEC memory regression test";
  }

  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadRealCva6PerfCountersTargetConfigTopForSecTests(
      library,
      *context,
      "real_cva6_perf_counters_module_with_target_config_sec_memory_probe");

  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  ASSERT_NE(dnl, nullptr);
  auto requestedTermID = detail::findTermByDisplayNameForTest(
      dnl, "dut.generic_counter_q_mem.RADDR[18]");
  if (!requestedTermID.has_value()) {
    // Different CVA6 target configs can infer a narrower generated memory
    // address port. The dependency regression only needs a real RADDR bit, not
    // a specific width-dependent index.
    requestedTermID = detail::findFirstTermByDisplayPrefixForTest(
        dnl, "dut.generic_counter_q_mem.RADDR[");
  }
  ASSERT_TRUE(requestedTermID.has_value());

  const auto probe =
      detail::probeRequestedBuilderOutputForTest(dnl, *requestedTermID);
  std::ostringstream normalizationChain;
  for (size_t index = 0; index < probe.normalizationChain.size(); ++index) {
    if (index != 0) {
      normalizationChain << " -> ";
    }
    normalizationChain << probe.normalizationChain[index];
  }
  std::ostringstream supportTerms;
  for (size_t index = 0; index < probe.rootSupportTerms.size(); ++index) {
    if (index != 0) {
      supportTerms << " | ";
    }
    supportTerms << probe.rootSupportTerms[index];
  }
  std::ostringstream combinationalInputs;
  for (size_t index = 0; index < probe.rootCombinationalInputs.size(); ++index) {
    if (index != 0) {
      combinationalInputs << " | ";
    }
    combinationalInputs << probe.rootCombinationalInputs[index];
  }
  std::ostringstream driverSpine;
  for (size_t index = 0; index < probe.driverSpine.size(); ++index) {
    if (index != 0) {
      driverSpine << " -> ";
    }
    driverSpine << probe.driverSpine[index];
  }

  ASSERT_TRUE(probe.normalizedRoot.has_value())
      << "normalization chain: " << normalizationChain.str();
  EXPECT_TRUE(probe.hasBuiltExpr)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " did not yield a valid clause-builder expression; support terms: "
      << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str();
  EXPECT_FALSE(probe.hasSkip)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " was skipped: " << probe.skipDetail
      << "; support terms: " << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str();
}

TEST_F(
    SequentialEquivalenceStrategyTests,
    StructuredMemoryDependencyBatchBuildsRealCva6TopPerfCounterWriteEnableRoot) {
  const auto context = resolveCva6SourceContextForSecTests();
  if (!context.has_value()) {
    GTEST_SKIP()
        << "CVA6 source tree is not available for the real-source SEC memory regression test";
  }

  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadRealCva6PerfCountersTargetConfigTopForSecTests(
      library,
      *context,
      "real_cva6_perf_counters_module_with_target_config_sec_we_probe");

  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  ASSERT_NE(dnl, nullptr);
  const auto skippedReportPath =
      std::filesystem::current_path() / "skipped_no_driver_pos.txt";
  std::filesystem::remove(skippedReportPath);
  const bool previousReportSkippedPOs =
      KEPLER_FORMAL::Config::getReportSkippedPOs();
  KEPLER_FORMAL::Config::setReportSkippedPOs(true);
  const auto selectedProbe =
      detail::findFirstBuildableOutputProbeByDisplayPrefixForTest(
          dnl,
          "dut.generic_counter_q_mem.WE[");
  KEPLER_FORMAL::Config::setReportSkippedPOs(previousReportSkippedPOs);
  ASSERT_TRUE(selectedProbe.has_value())
      << "No buildable generated CVA6 perf-counter memory WE bit was found";
  const auto& probe = *selectedProbe;
  std::ostringstream normalizationChain;
  for (size_t index = 0; index < probe.normalizationChain.size(); ++index) {
    if (index != 0) {
      normalizationChain << " -> ";
    }
    normalizationChain << probe.normalizationChain[index];
  }
  std::ostringstream supportTerms;
  for (size_t index = 0; index < probe.rootSupportTerms.size(); ++index) {
    if (index != 0) {
      supportTerms << " | ";
    }
    supportTerms << probe.rootSupportTerms[index];
  }
  std::ostringstream combinationalInputs;
  for (size_t index = 0; index < probe.rootCombinationalInputs.size(); ++index) {
    if (index != 0) {
      combinationalInputs << " | ";
    }
    combinationalInputs << probe.rootCombinationalInputs[index];
  }
  std::ostringstream driverSpine;
  for (size_t index = 0; index < probe.driverSpine.size(); ++index) {
    if (index != 0) {
      driverSpine << " -> ";
    }
    driverSpine << probe.driverSpine[index];
  }
  std::string skippedReport;
  if (std::ifstream skippedReportFile(skippedReportPath);
      skippedReportFile.good()) {
    std::ostringstream report;
    report << skippedReportFile.rdbuf();
    skippedReport = report.str();
  }

  ASSERT_TRUE(probe.normalizedRoot.has_value())
      << "normalization chain: " << normalizationChain.str();
  EXPECT_TRUE(probe.hasBuiltExpr)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " did not yield a valid clause-builder expression; support terms: "
      << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str()
      << "; skipped report: " << skippedReport;
  EXPECT_FALSE(probe.hasSkip)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " was skipped: " << probe.skipDetail
      << "; support terms: " << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str()
      << "; skipped report: " << skippedReport;
}

TEST_F(
    SequentialEquivalenceStrategyTests,
    StructuredMemoryDependencyBatchBuildsRealCva6TopPerfCounterWriteDataSliceRoot) {
  const auto context = resolveCva6SourceContextForSecTests();
  if (!context.has_value()) {
    GTEST_SKIP()
        << "CVA6 source tree is not available for the real-source SEC memory regression test";
  }

  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  const auto paths = buildExpandedCva6SlangArgsForSecTests(*context, "cva6");
  auto* top = loadSystemVerilogTopFromPaths(library, "cva6", paths);

  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  ASSERT_NE(dnl, nullptr);
  auto requestedTermID = detail::findTermByDisplayNameForTest(
      dnl,
      "cva6_gen_perf_counter_perf_counters_i.generic_counter_q_mem.WDATA[384]");
  if (!requestedTermID.has_value()) {
    // Keep the probe tied to the generated WDATA port while allowing the local
    // CVA6 config to choose a smaller packed memory width.
    requestedTermID = detail::findFirstTermByDisplayPrefixForTest(
        dnl,
        "cva6_gen_perf_counter_perf_counters_i.generic_counter_q_mem.WDATA[");
  }
  ASSERT_TRUE(requestedTermID.has_value());

  const auto skippedNoDriverReportPath =
      std::filesystem::current_path() / "skipped_no_driver_pos.txt";
  const auto skippedLogicalLoopReportPath =
      std::filesystem::current_path() / "skipped_logical_loop_pos.txt";
  std::filesystem::remove(skippedNoDriverReportPath);
  std::filesystem::remove(skippedLogicalLoopReportPath);
  const bool previousReportSkippedPOs =
      KEPLER_FORMAL::Config::getReportSkippedPOs();
  KEPLER_FORMAL::Config::setReportSkippedPOs(true);
  const auto probe =
      detail::probeRequestedBuilderOutputForTest(dnl, *requestedTermID);
  KEPLER_FORMAL::Config::setReportSkippedPOs(previousReportSkippedPOs);
  std::ostringstream normalizationChain;
  for (size_t index = 0; index < probe.normalizationChain.size(); ++index) {
    if (index != 0) {
      normalizationChain << " -> ";
    }
    normalizationChain << probe.normalizationChain[index];
  }
  std::ostringstream supportTerms;
  for (size_t index = 0; index < probe.rootSupportTerms.size(); ++index) {
    if (index != 0) {
      supportTerms << " | ";
    }
    supportTerms << probe.rootSupportTerms[index];
  }
  std::ostringstream combinationalInputs;
  for (size_t index = 0; index < probe.rootCombinationalInputs.size(); ++index) {
    if (index != 0) {
      combinationalInputs << " | ";
    }
    combinationalInputs << probe.rootCombinationalInputs[index];
  }
  std::ostringstream driverSpine;
  for (size_t index = 0; index < probe.driverSpine.size(); ++index) {
    if (index != 0) {
      driverSpine << " -> ";
    }
    driverSpine << probe.driverSpine[index];
  }
  auto readReportFile = [](const std::filesystem::path& path) {
    std::string contents;
    if (std::ifstream file(path); file.good()) {
      std::ostringstream buffer;
      buffer << file.rdbuf();
      contents = buffer.str();
    }
    return contents;
  };
  const auto skippedNoDriverReport = readReportFile(skippedNoDriverReportPath);
  const auto skippedLogicalLoopReport =
      readReportFile(skippedLogicalLoopReportPath);

  ASSERT_TRUE(probe.normalizedRoot.has_value())
      << "normalization chain: " << normalizationChain.str();
  EXPECT_TRUE(probe.hasBuiltExpr)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " did not yield a valid clause-builder expression; support terms: "
      << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str()
      << "; skipped no-driver report: " << skippedNoDriverReport
      << "; skipped logical-loop report: " << skippedLogicalLoopReport;
  EXPECT_FALSE(probe.hasSkip)
      << "normalized root " << probe.normalizedRootName
      << " model=" << probe.normalizedRootModelName
      << " was skipped: " << probe.skipDetail
      << "; support terms: " << supportTerms.str()
      << "; combinational inputs: " << combinationalInputs.str()
      << "; driver spine: " << driverSpine.str()
      << "; skipped no-driver report: " << skippedNoDriverReport
      << "; skipped logical-loop report: " << skippedLogicalLoopReport;
}

TEST_F(
    SequentialEquivalenceStrategyTests,
    SequentialDesignModelExtractModelsRealCva6PerfCountersTargetConfigMemory) {
  const auto context = resolveCva6SourceContextForSecTests();
  if (!context.has_value()) {
    GTEST_SKIP()
        << "CVA6 source tree is not available for the real-source SEC memory regression test";
  }

  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadRealCva6PerfCountersTargetConfigTopForSecTests(
      library,
      *context,
      "real_cva6_perf_counters_module_with_target_config_sec_memory_supported");

  const auto extracted = SequentialDesignModel::extract(top);
  // Guard the exact configured CVA6 perf-counter memory path used by full SEC.
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
}

namespace {

// The two smallest shapes an `x` literal takes in RTL: one branch of a
// register's next state, and one branch of a combinational output.
std::string xLiteralModuleSource(const std::string& name,
                                 const std::string& literal) {
  return "module " + name + R"((
  input  logic clk,
  input  logic s,
  input  logic a,
  output logic q,
  output logic y
);
  always_ff @(posedge clk) q <= s ? a : )" + literal + R"(;
  assign y = s ? a : )" + literal + R"(;
endmodule
)";
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailSecModelsXLiteralAsPermanentX) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* xTop = loadSystemVerilogTopFromSource(
      library, "x_literal", xLiteralModuleSource("x_literal", "1'bx"));
  auto* xCopy = loadSystemVerilogTopFromSource(
      library, "x_literal_copy", xLiteralModuleSource("x_literal_copy", "1'bx"));
  auto* zeroTop = loadSystemVerilogTopFromSource(
      library, "zero_literal", xLiteralModuleSource("zero_literal", "1'b0"));

  // The X literal is modeled, not skipped: both outputs stay covered and the
  // model carries uninitialized self-looping state for the literal.
  const auto extracted = SequentialDesignModel::extract(xTop);
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  EXPECT_EQ(extracted.observedOutputs.size(), 2u);
  size_t xStates = 0;
  for (const auto& [key, name] : extracted.displayNameByKey) {
    if (name.rfind("1'bx#", 0) != 0) {
      continue;
    }
    ++xStates;
    EXPECT_EQ(extracted.initialStateValueByKey.count(key), 0u);
    const auto nextIt = extracted.nextStateExprByStateKey.find(key);
    ASSERT_NE(nextIt, extracted.nextStateExprByStateKey.end());
    EXPECT_EQ(nextIt->second, BoolExpr::Var(extracted.inputVarByKey.at(key)));
  }
  // The frontend may share one constant net between the two literals.
  EXPECT_GE(xStates, 1u);
  EXPECT_LE(xStates, 2u);

  // X on both sides, and X against a synthesized don't-care value, are both
  // "no binary-defined difference" under the dual-rail encoding.
  for (auto* other : {xCopy, zeroTop}) {
    SequentialEquivalenceStrategy strategy(
        xTop, other, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
        SecEncoding::DualRailSteady);
    const auto result = strategy.run(4);
    EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent)
        << result.reason;
    EXPECT_EQ(result.totalOutputs, 2u);
    EXPECT_EQ(result.coveredOutputs, 2u);
  }

  // The binary encoding has no X value: the bit is an uninitialized register
  // there, so the dependent outputs are skipped rather than reported different.
  const auto binary = makeBinarySecStrategy(xTop, xCopy).run(4);
  EXPECT_NE(binary.status, SequentialEquivalenceStatus::Different);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractModelsInferredMemoryWithConstantFalseCommitGuard) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "qd_next_indexed_commit_constant_false_guard_skip_supported",
      R"(module qd_next_indexed_commit_constant_false_guard_skip_supported(
  input  logic       clk_i,
  input  logic [1:0] addr_i,
  input  logic [7:0] data_i,
  output logic [7:0] data_o
);
  logic [7:0] mem_q [0:3];
  logic [7:0] mem_d [0:3];
  logic [7:0] mem_next [0:3];

  always_comb begin
    mem_d = mem_q;
    mem_d[addr_i] = data_i;
  end

  always_comb begin
    for (int i = 0; i < 4; i++) begin
      mem_next[i] = mem_d[i];
      if (i == 0) begin
        mem_next[i] = mem_q[i];
      end
    end
  end

  always_ff @(posedge clk_i) begin
    mem_q <= mem_next;
  end

  assign data_o = mem_q[addr_i];
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.stateBits.empty());
  EXPECT_FALSE(extracted.nextStateExprByStateKey.empty());
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReportsStructuredMemoryDependencyNameForUndrivenAddressBit) {
  // Regression guard for CVA6 diag runs: structured-memory dependency
  // materialization may skip an internal root, and the skip diagnostic must
  // describe that root without using stale DNL terminals after clause building.
  ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "structured_memory_undriven_address_dependency",
      R"(module structured_memory_undriven_address_dependency(
  input  logic       clk_i,
  input  logic       we_i,
  input  logic       addr_i,
  input  logic [7:0] data_i,
  output logic [7:0] data_o
);
  logic [7:0] mem_q [0:3];
  logic       bad_addr_bit;

  always_ff @(posedge clk_i) begin
    if (we_i) begin
      mem_q[{1'b0, addr_i}] <= data_i;
    end
  end

  assign data_o = mem_q[{bad_addr_bit, addr_i}];
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.skippedObservedOutputs.empty());
  const auto hasStructuredMemorySkipDetail = std::any_of(
      extracted.connectivitySkipInfoByKey.begin(),
      extracted.connectivitySkipInfoByKey.end(),
      [](const auto& entry) {
        return entry.second.detail.find("Structured memory dependency") !=
                   std::string::npos &&
               entry.second.detail.find("mem_q_mem.RADDR[1]") !=
                   std::string::npos;
      });
  EXPECT_TRUE(hasStructuredMemorySkipDetail);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractMultipliesAsTheArithmeticDoesAtSmallWidths) {
  // The product of two operands, against the arithmetic, for every value of
  // the inputs. The shapes: operands with a sign extension, a zero extension
  // or none, either one the shorter, one bit wide, a truncated product, and
  // a value added to the product from either side.
  struct Shape {
    size_t aBits;
    bool aSigned;
    size_t bBits;
    bool bSigned;
    size_t productBits;
    // 0: a * b, 1: a * b + c, 2: c + a * b.
    int addend;
  };
  const std::vector<Shape> shapes = {
      {3, false, 3, false, 6, 0}, {3, true, 3, true, 6, 0},
      {2, true, 4, true, 6, 0},   {4, true, 2, true, 6, 0},
      {3, true, 4, false, 7, 0},  {4, true, 3, false, 7, 0},
      {4, false, 4, false, 4, 0}, {3, true, 3, true, 4, 0},
      {3, true, 3, true, 3, 0},   {1, false, 3, false, 4, 0},
      {1, true, 3, true, 4, 0},   {1, true, 1, true, 2, 0},
      {3, false, 3, false, 6, 1}, {3, true, 3, true, 6, 1},
      {3, true, 3, true, 6, 2},   {2, true, 4, false, 6, 1},
      {4, false, 2, true, 5, 2},
  };
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));

  for (size_t index = 0; index < shapes.size(); ++index) {
    const Shape& shape = shapes[index];
    const size_t width = shape.productBits;
    const std::string name = "multiply_shape_" + std::to_string(index);
    SCOPED_TRACE(name);
    const auto range = [](size_t bits) {
      return "[" + std::to_string(bits - 1) + ":0]";
    };
    const auto extended = [&](const std::string& port, size_t bits, bool isSigned) {
      if (bits == width) {
        return port;
      }
      const std::string fill =
          isSigned ? port + "[" + std::to_string(bits - 1) + "]" : "1'b0";
      return "{{" + std::to_string(width - bits) + "{" + fill + "}}, " + port + "}";
    };
    const std::string product = "a_x * b_x";
    auto* top = loadSystemVerilogTopFromSource(
        library, name,
        "module " + name + "(\n  input  logic " + range(shape.aBits) +
            " a_i,\n  input  logic " + range(shape.bBits) + " b_i,\n  input  logic " +
            range(width) + " c_i,\n  output logic " + range(width) +
            " p_o\n);\n  logic " + range(width) + " a_x;\n  logic " + range(width) +
            " b_x;\n  assign a_x = " + extended("a_i", shape.aBits, shape.aSigned) +
            ";\n  assign b_x = " + extended("b_i", shape.bBits, shape.bSigned) +
            ";\n  assign p_o = " +
            (shape.addend == 0 ? product
                               : shape.addend == 1 ? product + " + c_i"
                                                   : "c_i + " + product) +
            ";\nendmodule\n");
    const auto extracted = SequentialDesignModel::extract(top);
    ASSERT_FALSE(extracted.hasUnsupportedFeatures());
    ASSERT_TRUE(extracted.skippedObservedOutputs.empty());

    // A bit of a port, from its name: `p_o[3]`, or `p_o` for a port of one bit.
    const auto bitOf = [](const std::string& displayName, const std::string& port,
                          size_t& bit) {
      if (displayName.rfind(port, 0) != 0) {
        return false;
      }
      const std::string rest = displayName.substr(port.size());
      if (rest.empty()) {
        bit = 0;
        return true;
      }
      if (rest.front() != '[') {
        return false;
      }
      bit = std::stoul(rest.substr(1));
      return true;
    };
    std::vector<size_t> aVars(shape.aBits, 0), bVars(shape.bBits, 0), cVars(width, 0);
    for (const auto& key : extracted.environmentInputs) {
      const auto& displayName = extracted.displayNameByKey.at(key);
      size_t bit = 0;
      if (bitOf(displayName, "a_i", bit)) {
        aVars.at(bit) = extracted.inputVarByKey.at(key);
      } else if (bitOf(displayName, "b_i", bit)) {
        bVars.at(bit) = extracted.inputVarByKey.at(key);
      } else if (bitOf(displayName, "c_i", bit)) {
        cVars.at(bit) = extracted.inputVarByKey.at(key);
      }
    }
    std::vector<BoolExpr*> outputs(width, nullptr);
    for (const auto& [key, expr] : extracted.observedOutputExprByKey) {
      size_t bit = 0;
      if (bitOf(extracted.displayNameByKey.at(key), "p_o", bit)) {
        outputs.at(bit) = expr;
      }
    }
    ASSERT_EQ(std::count(outputs.begin(), outputs.end(), nullptr), 0);

    const auto valueOf = [](uint64_t raw, size_t bits, bool isSigned) {
      const int64_t value = static_cast<int64_t>(raw);
      return isSigned && ((raw >> (bits - 1)) & 1) != 0
                 ? value - (int64_t{1} << bits)
                 : value;
    };
    const uint64_t cValues = shape.addend == 0 ? 1 : uint64_t{1} << width;
    size_t wrong = 0;
    for (uint64_t a = 0; a < (uint64_t{1} << shape.aBits); ++a) {
      for (uint64_t b = 0; b < (uint64_t{1} << shape.bBits); ++b) {
        for (uint64_t c = 0; c < cValues; ++c) {
          std::unordered_map<size_t, bool> values;
          for (size_t bit = 0; bit < shape.aBits; ++bit) {
            values[aVars[bit]] = ((a >> bit) & 1) != 0;
          }
          for (size_t bit = 0; bit < shape.bBits; ++bit) {
            values[bVars[bit]] = ((b >> bit) & 1) != 0;
          }
          for (size_t bit = 0; shape.addend != 0 && bit < width; ++bit) {
            values[cVars[bit]] = ((c >> bit) & 1) != 0;
          }
          const uint64_t expected = static_cast<uint64_t>(
              valueOf(a, shape.aBits, shape.aSigned) *
                  valueOf(b, shape.bBits, shape.bSigned) +
              static_cast<int64_t>(c));
          for (size_t bit = 0; bit < width; ++bit) {
            wrong += outputs[bit]->evaluate(values) != (((expected >> bit) & 1) != 0);
          }
        }
      }
    }
    EXPECT_EQ(wrong, 0u);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReadsAnUndrivenNetBehindAMemoryAddressAsUnknown) {
  // A read address bit computed from a net without a driver. With high
  // impedance modeled, as SEC does, the gate reads the unknown value of the
  // net (IEEE Std 1800-2017, 6.7.1 and 11.4) and the memory stays in the
  // model. Without it the read data is skipped, as before.
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "structured_memory_unknown_address",
      R"(module structured_memory_unknown_address(
  input  logic       clk_i,
  input  logic       we_i,
  input  logic       sel_i,
  input  logic       addr_i,
  input  logic [7:0] data_i,
  output logic [7:0] data_o
);
  logic [7:0] mem_q [0:3];
  logic       floating;

  always_ff @(posedge clk_i) begin
    if (we_i) begin
      mem_q[{1'b0, addr_i}] <= data_i;
    end
  end

  assign data_o = mem_q[{floating & sel_i, addr_i}];
endmodule
)");

  EXPECT_FALSE(SequentialDesignModel::extract(top).skippedObservedOutputs.empty());

  const auto modeled = SequentialDesignModel::extract(top, {}, 0, false, true);
  EXPECT_FALSE(modeled.hasUnsupportedFeatures());
  EXPECT_EQ(modeled.coveredObservedOutputCount(), 8u);
  EXPECT_TRUE(modeled.skippedObservedOutputs.empty());
  EXPECT_TRUE(modeled.connectivitySkipInfoByKey.empty());
  EXPECT_EQ(
      std::count_if(
          modeled.displayNameByKey.begin(),
          modeled.displayNameByKey.end(),
          [](const auto& entry) { return entry.second.starts_with("undriven#"); }),
      1);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReadsUnknownValuesOnMemoryPins) {
  // One pin of a memory behind a buffer of its top input ("driven"), behind
  // an AND of that input and a net without a driver ("undriven"), or on such
  // a net itself ("direct"). With high impedance modeled, as SEC does, a pin
  // behind the gate or on the net itself reads the unknown value of the net
  // (IEEE Std 1800-2017, 6.7.1 and 11.4) and the memory stays in the model.
  // Two rules stay as without high impedance: the clock is not read as a
  // value, and an enable that sits on such a net itself is a write that
  // never happens.
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel = createSinglePortMemoryModel(primitives, "MEM_PINS", true);
  auto* bufferModel = createBufModel(primitives);
  auto* andModel = createAnd2Model(primitives);

  for (const std::string pin : {"CLK", "RST", "CE", "WE", "ADDR", "WDATA", "WMASK"}) {
    for (const std::string source : {"driven", "undriven", "direct"}) {
      SCOPED_TRACE(pin + " " + source);
      auto* top = createSinglePortMemoryTop(library, pin + "_" + source, memoryModel);
      auto* memory = top->getInstance(NLName("mem0"));
      auto* bus = memoryModel->getBusTerm(NLName(pin));
      auto* pinTerm = memory->getInstTerm(
          bus != nullptr ? static_cast<SNLBitTerm*>(bus->getBit(0))
                         : memoryModel->getScalarTerm(NLName(pin)));
      auto* floating = SNLScalarNet::create(top, NLName("floating"));
      if (source == "direct") {
        pinTerm->setNet(floating);
      } else {
        auto* gateModel = source == "driven" ? bufferModel : andModel;
        auto* gate = SNLInstance::create(top, gateModel, NLName("pin_gate"));
        auto* behind = SNLScalarNet::create(top, NLName("behind"));
        gate->getInstTerm(gateModel->getScalarTerm(NLName("A")))->setNet(pinTerm->getNet());
        if (source == "undriven") {
          gate->getInstTerm(gateModel->getScalarTerm(NLName("B")))->setNet(floating);
        }
        gate->getInstTerm(gateModel->getScalarTerm(NLName("Y")))->setNet(behind);
        pinTerm->setNet(behind);
      }
      for (const bool unknowns : {false, true}) {
        SCOPED_TRACE(unknowns ? "high impedance modeled" : "high impedance not modeled");
        const auto extracted = SequentialDesignModel::extract(top, {}, 0, true, unknowns);
        const bool enable = pin == "CE" || pin == "WE";
        const bool readsUnknown = unknowns && source != "driven" && pin != "CLK" &&
                                  !(enable && source == "direct");
        const bool modeled =
            source == "driven" || readsUnknown || (bus == nullptr && pin != "RST");
        EXPECT_FALSE(extracted.hasUnsupportedFeatures());
        EXPECT_EQ(extracted.coveredObservedOutputCount(), modeled ? 4u : 0u);
        EXPECT_EQ(extracted.stateBits.size(), !modeled ? 0u : readsUnknown ? 21u : 20u);
        EXPECT_EQ(
            std::count_if(
                extracted.displayNameByKey.begin(),
                extracted.displayNameByKey.end(),
                [](const auto& entry) { return entry.second.starts_with("undriven#"); }),
            readsUnknown ? 1 : 0);
      }
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsUndrivenMemoryWriteEnablePort) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel = createSinglePortMemoryModel(primitives, "MEM_DISABLED_WE");
  auto* top = SNLDesign::create(
      library,
      SNLDesign::Type::Standard,
      NLName("structured_memory_undriven_write_enable_port"));
  auto* topClock =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("clk"));
  auto* topChipEnable =
      SNLScalarTerm::create(top, SNLTerm::Direction::Input, NLName("ce"));
  auto* topAddress =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 1, 0, NLName("addr"));
  auto* topWriteData =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 3, 0, NLName("wdata"));
  auto* topWriteMask =
      SNLBusTerm::create(top, SNLTerm::Direction::Input, 3, 0, NLName("wmask"));
  auto* topOut =
      SNLBusTerm::create(top, SNLTerm::Direction::Output, 3, 0, NLName("out"));

  auto* memory = SNLInstance::create(top, memoryModel, NLName("mem0"));
  auto* clockNet = SNLScalarNet::create(top, NLName("clk_net"));
  auto* chipEnableNet = SNLScalarNet::create(top, NLName("ce_net"));
  auto* undrivenWriteEnableNet = SNLScalarNet::create(top, NLName("we_net"));
  auto* addressNet = SNLBusNet::create(top, 1, 0, NLName("addr_net"));
  auto* writeDataNet = SNLBusNet::create(top, 3, 0, NLName("wdata_net"));
  auto* writeMaskNet = SNLBusNet::create(top, 3, 0, NLName("wmask_net"));
  auto* outNet = SNLBusNet::create(top, 3, 0, NLName("out_net"));

  topClock->setNet(clockNet);
  topChipEnable->setNet(chipEnableNet);
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("CLK")))->setNet(clockNet);
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("CE")))->setNet(chipEnableNet);
  memory->getInstTerm(memoryModel->getScalarTerm(NLName("WE")))
      ->setNet(undrivenWriteEnableNet);

  auto* modelAddress = memoryModel->getBusTerm(NLName("ADDR"));
  auto* modelWriteData = memoryModel->getBusTerm(NLName("WDATA"));
  auto* modelWriteMask = memoryModel->getBusTerm(NLName("WMASK"));
  auto* modelReadData = memoryModel->getBusTerm(NLName("RDATA"));
  for (int bit = 0; bit <= 1; ++bit) {
    topAddress->getBit(bit)->setNet(addressNet->getBit(bit));
    memory->getInstTerm(modelAddress->getBit(bit))->setNet(addressNet->getBit(bit));
  }
  for (int bit = 0; bit <= 3; ++bit) {
    topWriteData->getBit(bit)->setNet(writeDataNet->getBit(bit));
    topWriteMask->getBit(bit)->setNet(writeMaskNet->getBit(bit));
    topOut->getBit(bit)->setNet(outNet->getBit(bit));
    memory->getInstTerm(modelWriteData->getBit(bit))->setNet(writeDataNet->getBit(bit));
    memory->getInstTerm(modelWriteMask->getBit(bit))->setNet(writeMaskNet->getBit(bit));
    memory->getInstTerm(modelReadData->getBit(bit))->setNet(outNet->getBit(bit));
  }

  const auto extracted = SequentialDesignModel::extract(top);

  auto findInputVarContaining = [&](std::string_view needle) {
    std::optional<size_t> varID;
    for (const auto& key : extracted.environmentInputs) {
      const auto nameIt = extracted.displayNameByKey.find(key);
      const auto varIt = extracted.inputVarByKey.find(key);
      if (nameIt == extracted.displayNameByKey.end() ||
          varIt == extracted.inputVarByKey.end()) {
        continue;
      }
      if (nameIt->second.find(needle) != std::string::npos) {
        varID = varIt->second;
        break;
      }
    }
    return varID;
  };
  const auto disabledWriteDataVar = findInputVarContaining("wdata[0]");

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  if (disabledWriteDataVar.has_value()) {
    for (const auto& [_, nextStateExpr] : extracted.nextStateExprByStateKey) {
      EXPECT_EQ(nextStateExpr->getSupportVars().count(*disabledWriteDataVar), 0u)
          << "An undriven write-enable port must not pull its write-data cone "
             "into the modeled memory transition";
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractReportsSkippedMemoryWriteEnableDependencies) {
  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel = createSinglePortMemoryModel(primitives, "MEM_SKIPPED_WE");
  auto* bufferModel = createBufModel(primitives);

  for (const auto type :
       {SNLNet::Type::Standard, SNLNet::Type::AssignX, SNLNet::Type::AssignZ}) {
    const bool unknown = type != SNLNet::Type::Standard;
    const std::string name = type == SNLNet::Type::AssignX ? "x_enable" :
        type == SNLNet::Type::AssignZ ? "z_enable" : "undriven_enable";
    SCOPED_TRACE(name);
    auto* top = createSinglePortMemoryTop(
        library, name, memoryModel, std::nullopt, false, nullptr, true);
    auto* source = SNLScalarNet::create(top, NLName("we_source"));
    source->setType(type);
    auto* buffer = SNLInstance::create(top, bufferModel, NLName("we_buffer"));
    buffer->getInstTerm(bufferModel->getScalarTerm(NLName("A")))->setNet(source);
    buffer->getInstTerm(bufferModel->getScalarTerm(NLName("Y")))
        ->setNet(top->getInstance(NLName("mem0"))
                     ->getInstTerm(memoryModel->getScalarTerm(NLName("WE")))
                     ->getNet());

    // The buffer makes WE a dependency cone whose skipped frontier must keep
    // the existing disabled-write behavior while identifying its cause.
    testing::internal::CaptureStderr();
    const auto extracted = SequentialDesignModel::extract(top);
    const std::string diagnostics = testing::internal::GetCapturedStderr();

    const auto skipStart = diagnostics.find(
        "structured memory dependency build skipped requested=MEM_SKIPPED_WE.WE");
    ASSERT_NE(skipStart, std::string::npos) << diagnostics;
    const auto skip = diagnostics.substr(
        skipStart, diagnostics.find('\n', skipStart) - skipStart);
    EXPECT_NE(skip.find(unknown ? "reason=unknown_constant" : "reason=no_driver"),
              std::string::npos) << skip;
    if (unknown) {
      EXPECT_NE(skip.find(type == SNLNet::Type::AssignX ?
                             "unsupported X constant (1'bx)" :
                             "unsupported Z constant (1'bz)"),
                std::string::npos) << skip;
      EXPECT_NE(skip.find("we_buffer.A"), std::string::npos) << skip;
    }
    EXPECT_FALSE(extracted.hasUnsupportedFeatures());
    EXPECT_EQ(extracted.observedOutputs.size(), 4u);
    EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
    ASSERT_EQ(extracted.stateBits.size(), 20u);
    ASSERT_EQ(extracted.nextStateExprByStateKey.size(), 20u);
    size_t heldCells = 0;
    for (const auto& stateKey : extracted.stateBits) {
      if (extracted.displayNameByKey.at(stateKey).find(".__MEM_CELL[") ==
          std::string::npos) {
        continue;
      }
      const auto* nextState = extracted.nextStateExprByStateKey.at(stateKey);
      EXPECT_EQ(nextState->getOp(), KEPLER_FORMAL::Op::VAR);
      EXPECT_EQ(nextState->getId(), extracted.inputVarByKey.at(stateKey));
      ++heldCells;
    }
    EXPECT_EQ(heldCells, 16u);

    // The cells of a model with unknown values, as SEC builds it, and how
    // many of them keep their value for ever.
    const auto cellsOf = [](SNLDesign* design) {
      const auto modeled = SequentialDesignModel::extract(design, {}, 0, false, true);
      EXPECT_TRUE(modeled.skippedObservedOutputs.empty());
      std::pair<size_t, size_t> cells{0, 0};
      for (const auto& stateKey : modeled.stateBits) {
        if (modeled.displayNameByKey.at(stateKey).find(".__MEM_CELL[") ==
            std::string::npos) {
          continue;
        }
        ++cells.first;
        if (modeled.nextStateExprByStateKey.at(stateKey)->getOp() ==
            KEPLER_FORMAL::Op::VAR) {
          ++cells.second;
        }
      }
      return cells;
    };
    // The enable behind the buffer reads the unknown value: a write may
    // happen, so no cell is held.
    EXPECT_EQ(cellsOf(top), (std::pair<size_t, size_t>{16, 0}));

    // An enable that is the unknown value itself, without a gate, stays a
    // write that never happens.
    auto* direct = createSinglePortMemoryTop(
        library, name + "_direct", memoryModel, std::nullopt, false, nullptr, true);
    direct->getInstance(NLName("mem0"))
        ->getInstTerm(memoryModel->getScalarTerm(NLName("WE")))
        ->getNet()
        ->setType(type);
    EXPECT_EQ(cellsOf(direct), (std::pair<size_t, size_t>{16, 16}));
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       OpaqueEnabledMemoryWriteDataSkipsReadOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_OPAQUE_ENABLED_WRITE");
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library,
      "structured_memory_opaque_enabled_write",
      memoryModel,
      std::nullopt,
      false,
      opaqueModel);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  EXPECT_EQ(extracted.skippedObservedOutputs.size(), 4u);
  for (const auto& output : extracted.skippedObservedOutputs) {
    const auto skip = extracted.connectivitySkipInfoByKey.find(output);
    ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
    EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
    EXPECT_NE(skip->second.detail.find("opaque_wdata"), std::string::npos);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       OpaqueDisabledMemoryWriteDataDoesNotSkipReadOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_OPAQUE_DISABLED_WRITE");
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library,
      "structured_memory_opaque_disabled_write",
      memoryModel,
      std::nullopt,
      false,
      opaqueModel,
      true);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs.size(), 4u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  const auto opaqueOutput =
      findKeyByDisplayName(extracted, "opaque_wdata.Y[0]");
  EXPECT_EQ(
      extracted.inputVarByKey.find(opaqueOutput),
      extracted.inputVarByKey.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksPropagatesEnabledMemoryWriteThroughResetModel) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_RESET_DEPENDENCY", true);
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library, "memory_reset_dependency", memoryModel, std::nullopt, false,
      opaqueModel);

  EXPECT_EQ(findOpaqueReachedOutputNamesForTest(top, "opaque_wdata.Y[0]"),
            (std::vector<std::string>{
                "out[0]", "out[1]", "out[2]", "out[3]"}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksToleratesMissingOptionalMemoryResetTerm) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_NULL_RESET_DEPENDENCY");
  auto interface = SNLDesignModeling::getMemoryInterface(memoryModel);
  interface.resetMode = SNLDesignModeling::MemoryResetMode::AsyncHigh;
  SNLDesignModeling::setMemoryInterface(memoryModel, interface);
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library, "memory_null_reset_dependency", memoryModel, std::nullopt,
      false, opaqueModel);

  EXPECT_EQ(findOpaqueReachedOutputNamesForTest(top, "opaque_wdata.Y[0]"),
            (std::vector<std::string>{
                "out[0]", "out[1]", "out[2]", "out[3]"}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksRejectsMismatchedMemoryReadShape) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_BAD_READ_SHAPE");
  auto interface = SNLDesignModeling::getMemoryInterface(memoryModel);
  interface.readPorts.front().address.pop_back();
  SNLDesignModeling::setMemoryInterface(memoryModel, interface);
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library, "memory_bad_read_shape", memoryModel, std::nullopt, false,
      opaqueModel);

  EXPECT_TRUE(
      findOpaqueReachedOutputNamesForTest(top, "opaque_wdata.Y[0]").empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksRejectsUnsupportedMemoryWriteShape) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_BAD_WRITE_SHAPE");
  auto interface = SNLDesignModeling::getMemoryInterface(memoryModel);
  interface.writePorts.front().extraWriteInputs.push_back(
      {interface.writePorts.front().data.front()});
  SNLDesignModeling::setMemoryInterface(memoryModel, interface);
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library, "memory_bad_write_shape", memoryModel, std::nullopt, false,
      opaqueModel);

  EXPECT_TRUE(
      findOpaqueReachedOutputNamesForTest(top, "opaque_wdata.Y[0]").empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksTreatsDisconnectedMemoryWriteEnableAsDisabled) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_DISCONNECTED_WE");
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createSinglePortMemoryTop(
      library, "memory_disconnected_we", memoryModel, std::nullopt, false,
      opaqueModel);
  top->getInstance(NLName("mem0"))
      ->getInstTerm(memoryModel->getScalarTerm(NLName("WE")))
      ->setNet(nullptr);

  EXPECT_TRUE(
      findOpaqueReachedOutputNamesForTest(top, "opaque_wdata.Y[0]").empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsWholeMemoryForUndrivenWriteData) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel = createSinglePortMemoryModel(primitives, "MEM_FLOAT_WDATA");
  auto* top = createSinglePortMemoryTop(
      library, "structured_memory_undriven_write_data", memoryModel, 0);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.connectivitySkipInfoByKey.empty());
  EXPECT_FALSE(extracted.skippedObservedOutputs.empty());
  EXPECT_TRUE(std::any_of(
      extracted.connectivitySkipInfoByKey.begin(),
      extracted.connectivitySkipInfoByKey.end(),
      [](const auto& entry) {
        return entry.second.detail.find("Structured memory dependency") !=
               std::string::npos;
      }));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsWholeMemoryForUndrivenReset) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* memoryModel =
      createSinglePortMemoryModel(primitives, "MEM_FLOAT_RST", true);
  auto* top = createSinglePortMemoryTop(
      library,
      "structured_memory_undriven_reset",
      memoryModel,
      std::nullopt,
      true);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.connectivitySkipInfoByKey.empty());
  EXPECT_FALSE(extracted.skippedObservedOutputs.empty());
  EXPECT_TRUE(std::any_of(
      extracted.connectivitySkipInfoByKey.begin(),
      extracted.connectivitySkipInfoByKey.end(),
      [](const auto& entry) {
        return entry.second.detail.find("Structured memory dependency") !=
               std::string::npos;
      }));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractModelsInferredStructMemoryWithLogicalOrCommitGuard) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = loadSystemVerilogTopFromSource(
      library,
      "qd_next_local_commit_logical_or_supported",
      R"(module qd_next_local_commit_logical_or_supported(
  input  logic       clk_i,
  input  logic [1:0] addr_i,
  input  logic [1:0] mode_i,
  input  logic [1:0] access_i,
  input  logic [3:0] payload_i,
  output logic [7:0] data_o
);
  typedef struct packed {
    logic [1:0] mode;
    logic [1:0] access;
    logic [3:0] payload;
  } entry_t;

  entry_t mem_q [0:3];
  entry_t mem_d [0:3];
  entry_t mem_next [0:3];

  always_comb begin
    mem_d = mem_q;
    mem_d[addr_i].mode = mode_i;
    mem_d[addr_i].access = access_i;
    mem_d[addr_i].payload = payload_i;
  end

  always_comb begin
    for (int i = 0; i < 4; i++) begin
      mem_next[i] = mem_d[i];
      if ((mem_d[i].mode == 2'b11) || (mem_d[i].access == 2'b01)) begin
        mem_next[i] = mem_q[i];
      end
    end
  end

  always_ff @(posedge clk_i) begin
    mem_q <= mem_next;
  end

  assign data_o = {mem_q[addr_i].mode, mem_q[addr_i].access, mem_q[addr_i].payload};
endmodule
)");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_FALSE(extracted.stateBits.empty());
  EXPECT_FALSE(extracted.nextStateExprByStateKey.empty());
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsCombinationalInstancesWithoutStateOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createCombinationalInvTop(library, "top", invModel);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.stateBits.empty());
  EXPECT_EQ(extracted.observedOutputs.size(), 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPropagatesNoDriverSkipsToStateAndOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createPartialCoverageNoDriverTop(library, "top");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 2u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedStateBits.size(), 1u);
  EXPECT_NE(
      std::find(
          extracted.observedOutputs.begin(),
          extracted.observedOutputs.end(),
          findKeyByDisplayName(extracted, "good[0]")),
      extracted.observedOutputs.end());
  EXPECT_EQ(
      extracted.skippedObservedOutputs.front(),
      findKeyByDisplayName(extracted, "bad[0]"));
  const auto badKey = findKeyByDisplayName(extracted, "bad[0]");
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(badKey),
            extracted.connectivitySkipInfoByKey.end());
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(stateKey),
            extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(
      extracted.connectivitySkipInfoByKey.at(stateKey).origin,
      ConnectivitySkipOrigin::NoDriver);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPropagatesNestedNoDriverDataConeSkips) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  auto* top =
      createPartialCoverageNoDriverDataConeTop(library, "top", andModel);

  const auto extracted = SequentialDesignModel::extract(top);

  // A no-driver buried below a sequential data cone makes the state update
  // unmodelable. Outputs that depend on that state must be skipped instead of
  // comparing arbitrary private symbols between the two SEC sides.
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 2u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  const auto badKey = findKeyByDisplayName(extracted, "bad[0]");
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(badKey),
            extracted.connectivitySkipInfoByKey.end());
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(stateKey),
            extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(
      extracted.connectivitySkipInfoByKey.at(stateKey).origin,
      ConnectivitySkipOrigin::NoDriver);

  // With high impedance modeled, as SEC does, the net that the gate reads is
  // an unknown value like an x literal (IEEE Std 1800-2017, 6.7.1 and 11.4):
  // a state of its own that stays unknown, never a private symbol, and the
  // register that reads it stays in the model.
  const auto modeled = SequentialDesignModel::extract(top, {}, 0, false, true);
  EXPECT_EQ(modeled.coveredObservedOutputCount(), 2u);
  EXPECT_TRUE(modeled.skippedStateBits.empty());
  EXPECT_TRUE(modeled.connectivitySkipInfoByKey.empty());
  EXPECT_EQ(
      std::count_if(
          modeled.displayNameByKey.begin(),
          modeled.displayNameByKey.end(),
          [](const auto& entry) { return entry.second.starts_with("undriven#"); }),
      1);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPropagatesMultiDriverSkipsToStateAndOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createPartialCoverageMultiDriverTop(library, "top", invModel);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 2u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedStateBits.size(), 1u);
  const auto badKey = findKeyByDisplayName(extracted, "bad[0]");
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(badKey),
            extracted.connectivitySkipInfoByKey.end());
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(stateKey),
            extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(
      extracted.connectivitySkipInfoByKey.at(stateKey).origin,
      ConnectivitySkipOrigin::MultiDriver);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPropagatesLogicalLoopSkipsToStateAndOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createPartialCoverageLogicalLoopTop(library, "top");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.totalObservedOutputCount(), 2u);
  EXPECT_EQ(extracted.coveredObservedOutputCount(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedStateBits.size(), 1u);
  const auto badKey = findKeyByDisplayName(extracted, "bad[0]");
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(badKey),
            extracted.connectivitySkipInfoByKey.end());
  ASSERT_NE(extracted.connectivitySkipInfoByKey.find(stateKey),
            extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(
      extracted.connectivitySkipInfoByKey.at(stateKey).origin,
      ConnectivitySkipOrigin::LogicalLoop);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPreservesSetHighControlSemantics) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createSetOnlySequentialModel(primitives, "DFF_SET");
  auto* top = createSetOnlySequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);
  const auto stateKey = extracted.stateBits.front();
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto setKey = findKeyByDisplayName(extracted, "set[0]");
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);

  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(setKey), true}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(setKey), false}}));
  EXPECT_FALSE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(setKey), false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPreservesEnableAndResetControlSemantics) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createDffreTop(library, "top");

  const auto extracted = SequentialDesignModel::extract(top);
  const auto stateKey = extracted.stateBits.front();
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto enKey = findKeyByDisplayName(extracted, "en[0]");
  const auto rstKey = findKeyByDisplayName(extracted, "rst[0]");
  const size_t stateVar = extracted.inputVarByKey.at(stateKey);
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);

  EXPECT_FALSE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(enKey), true},
       {extracted.inputVarByKey.at(rstKey), true},
       {stateVar, true}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(enKey), true},
       {extracted.inputVarByKey.at(rstKey), false},
       {stateVar, false}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(enKey), false},
       {extracted.inputVarByKey.at(rstKey), false},
       {stateVar, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTreatsOpaqueClockGateLatchAsOpaque) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  auto* latchModel = createOpaqueClockGateLatchModel(primitives);
  auto* top = createClockGateLatchDffTop(
      library, "top", andModel, latchModel);

  const auto extracted = SequentialDesignModel::extract(top);
  const auto outputKey = findKeyByDisplayName(extracted, "out[0]");
  const auto latchKey =
      findKeyByDisplayName(extracted, "clock_gate_i.en_latch.Q[0]");

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.front(), outputKey);
  const auto skip = extracted.connectivitySkipInfoByKey.find(outputKey);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("clock_gate_i.en_latch"),
            std::string::npos);
  EXPECT_NE(skip->second.detail.find("DLATCH_N"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Q[0]"), std::string::npos);
  EXPECT_NE(
      skip->second.detail.find(
          "no initialized combinational truth table or usable sequential model"),
      std::string::npos);
  EXPECT_EQ(extracted.inputVarByKey.find(latchKey), extracted.inputVarByKey.end());
  EXPECT_EQ(
      std::find(
          extracted.environmentInputs.begin(),
          extracted.environmentInputs.end(),
          latchKey),
      extracted.environmentInputs.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTreatsNajaLatchModelAsOpaque) {
  // Opaque latches are the behavior with the latch abstraction switched off.
  const ScopedLatchAbstraction disabled(false);
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createDirectLatchTop(library, "top", NLDB0::getDLatch());

  const auto extracted = SequentialDesignModel::extract(top);
  const auto outputKey = findKeyByDisplayName(extracted, "out[0]");
  const auto latchKey = findKeyByDisplayName(extracted, "latch0.Q[0]");

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.stateBits.empty());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.front(), outputKey);
  const auto skip = extracted.connectivitySkipInfoByKey.find(outputKey);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("latch0"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("naja_dlatch"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Q[0]"), std::string::npos);
  EXPECT_NE(
      skip->second.detail.find(
          "Naja latch sequential models are not supported by SEC"),
      std::string::npos);
  EXPECT_EQ(extracted.inputVarByKey.find(latchKey),
            extracted.inputVarByKey.end());
  EXPECT_EQ(
      std::find(
          extracted.environmentInputs.begin(),
          extracted.environmentInputs.end(),
          latchKey),
      extracted.environmentInputs.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTreatsModeledClockGateLatchAsOpaque) {
  // Opaque latches are the behavior with the latch abstraction switched off.
  const ScopedLatchAbstraction disabled(false);
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* andModel = createAnd2Model(primitives);
  auto* top = createClockGateLatchDffTop(
      library, "top", andModel, NLDB0::getDLatch());

  const auto extracted = SequentialDesignModel::extract(top);
  const auto outputKey = findKeyByDisplayName(extracted, "out[0]");
  const auto latchKey =
      findKeyByDisplayName(extracted, "clock_gate_i.en_latch.Q[0]");

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  EXPECT_EQ(extracted.skippedObservedOutputs.front(), outputKey);
  const auto skip = extracted.connectivitySkipInfoByKey.find(outputKey);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("clock_gate_i.en_latch"),
            std::string::npos);
  EXPECT_NE(skip->second.detail.find("naja_dlatch"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Q[0]"), std::string::npos);
  EXPECT_NE(
      skip->second.detail.find(
          "Naja latch sequential models are not supported by SEC"),
      std::string::npos);
  EXPECT_EQ(extracted.inputVarByKey.find(latchKey),
            extracted.inputVarByKey.end());
  EXPECT_EQ(
      std::find(
          extracted.environmentInputs.begin(),
          extracted.environmentInputs.end(),
          latchKey),
      extracted.environmentInputs.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractTreatsNamedClockTreeBufferAsCarrier) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* bufferModel = createBufModel(primitives);
  auto* top = createClockTreeBufferedDffTop(library, "top", bufferModel);

  const ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto extracted = SequentialDesignModel::extract(top);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();
  expectAllExpressionSupportIsPublished(extracted);
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto clockKey = findKeyByDisplayName(extracted, "clk[0]");
  const size_t stateVar = extracted.inputVarByKey.at(stateKey);
  const size_t clockVar = extracted.inputVarByKey.at(clockKey);
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(expr->getSupportVars().count(clockVar), 0u);
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true}, {stateVar, false}}));
  EXPECT_FALSE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false}, {stateVar, true}}));
  const std::string structureIndexBuilt =
      "immutable clock structure indexed terms=";
  const size_t firstStructureIndex = stderrOutput.find(structureIndexBuilt);
  ASSERT_NE(firstStructureIndex, std::string::npos) << stderrOutput;
  EXPECT_EQ(
      stderrOutput.find(
          structureIndexBuilt,
          firstStructureIndex + structureIndexBuilt.size()),
      std::string::npos)
      << stderrOutput;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractDoesNotTreatDataClkbufCellAsClockCarrier) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* dataBufferModel =
      createBufModelWithName(primitives, "sky130_fd_sc_hs__clkbuf_1");
  auto* top = createDataBufferedDffTop(library, "top", dataBufferModel);

  const auto extracted = SequentialDesignModel::extract(top);
  expectAllExpressionSupportIsPublished(extracted);
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.Q[0]");
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto clockKey = findKeyByDisplayName(extracted, "clk[0]");
  const size_t inVar = extracted.inputVarByKey.at(inKey);
  const size_t clockVar = extracted.inputVarByKey.at(clockKey);
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);

  // sky130hs uses clkbuf cells for ordinary routed data too.  Only a branch
  // that structurally traces to the top clock may become a SEC clock carrier.
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(expr->getSupportVars().count(inVar), 1u);
  EXPECT_EQ(expr->getSupportVars().count(clockVar), 0u);
  EXPECT_NE(
      std::find(
          extracted.clockCarrierVarIDs.begin(),
          extracted.clockCarrierVarIDs.end(),
          clockVar),
      extracted.clockCarrierVarIDs.end());
  EXPECT_EQ(
      std::find(
          extracted.clockCarrierVarIDs.begin(),
          extracted.clockCarrierVarIDs.end(),
          inVar),
      extracted.clockCarrierVarIDs.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractDoesNotPublishConstantInternalBoundaryInputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* anchorModel = createConstantLowModel(primitives);
  auto* top = createConstantDrivenDffTop(library, "top", anchorModel);

  const auto extracted = SequentialDesignModel::extract(top);
  expectAllExpressionSupportIsPublished(extracted);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.nextStateExprByStateKey.size(), 1u);
  EXPECT_EQ(extracted.nextStateExprByStateKey.begin()->second->toString(), "0");
  for (const auto& key : extracted.environmentInputs) {
    const auto nameIt = extracted.displayNameByKey.find(key);
    ASSERT_NE(nameIt, extracted.displayNameByKey.end());
    EXPECT_NE(nameIt->second, "ff0.D[0]");
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsNullTop) {
  EXPECT_THROW(
      static_cast<void>(SequentialDesignModel::extract(nullptr)),
      std::invalid_argument);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsMissingUniverse) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top = createDffTop(library, "top", invModel, false, false);
  NLUniverse::get()->destroy();

  EXPECT_THROW(
      static_cast<void>(SequentialDesignModel::extract(top)),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsOutputDrivenBySequentialWithoutModel) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNoDataSequentialModel(primitives, "SEQ_NO_D");
  auto* top = createNoDataSequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);
  const auto opaqueState = findKeyByDisplayName(extracted, "ff0.Q[0]");

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.stateBits.empty());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  const auto skip = extracted.connectivitySkipInfoByKey.find(
      extracted.skippedObservedOutputs.front());
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("ff0"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("SEQ_NO_D"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Q[0]"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Missing Naja sequential model"),
            std::string::npos);
  EXPECT_EQ(
      std::find(
          extracted.environmentInputs.begin(),
          extracted.environmentInputs.end(),
          opaqueState),
      extracted.environmentInputs.end());
  EXPECT_EQ(extracted.inputVarByKey.find(opaqueState),
            extracted.inputVarByKey.end());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsSequentialWithUnsupportedUpdatePin) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createExtraUpdatePinSequentialModel(primitives, "SEQ_ADDR");
  auto* top = createExtraUpdatePinSequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.stateBits.empty());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  ASSERT_EQ(extracted.skippedObservedOutputs.size(), 1u);
  const auto skip = extracted.connectivitySkipInfoByKey.find(
      extracted.skippedObservedOutputs.front());
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("update pin `A`"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSupportsResetSetControlStyles) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createResetSetSequentialModel(primitives, "SEQ_RST_SET");
  auto* top = createResetSetSequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.stateBits.size(), 1u);
  ASSERT_EQ(extracted.topOutputKeys.size(), 1u);
  EXPECT_EQ(extracted.observedOutputs.size(), extracted.topOutputKeys.size());
  EXPECT_TRUE(extracted.initialStateValueByKey.empty());

  const auto stateKey = extracted.stateBits.front();
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto rstKey = findKeyByDisplayName(extracted, "rst[0]");
  const auto setKey = findKeyByDisplayName(extracted, "set[0]");
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);

  EXPECT_FALSE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(rstKey), true},
       {extracted.inputVarByKey.at(setKey), false}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(rstKey), false},
       {extracted.inputVarByKey.at(setKey), true}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(rstKey), false},
       {extracted.inputVarByKey.at(setKey), false}}));
  EXPECT_TRUE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), false},
       {extracted.inputVarByKey.at(rstKey), true},
       {extracted.inputVarByKey.at(setKey), true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSupportsConstantAndTerminalStateNodes) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);

  using Expression = SNLDesignModeling::BooleanExpression;
  using Operator = Expression::Operator;
  Expression nextState;
  const auto dataNode =
      nextState.addTerm(model->getScalarTerm(NLName("D")));
  const auto stateNode =
      nextState.addTerm(model->getScalarTerm(NLName("STATE")));
  const auto falseNode = nextState.addConstant(false);
  const auto toggled =
      nextState.addOperation(Operator::Xor, {dataNode, stateNode});
  nextState.root =
      nextState.addOperation(Operator::Or, {toggled, falseNode});
  sequentialModel.states.front().nextState = std::move(nextState);
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  ASSERT_FALSE(extracted.hasUnsupportedFeatures());
  const auto stateKey = findKeyByDisplayName(extracted, "ff0.STATE[0]");
  const auto dataKey = findKeyByDisplayName(extracted, "in[0]");
  const auto stateVar = extracted.inputVarByKey.at(stateKey);
  const auto dataVar = extracted.inputVarByKey.at(dataKey);
  auto* next = extracted.nextStateExprByStateKey.at(stateKey);
  EXPECT_FALSE(next->evaluate({{dataVar, false}, {stateVar, false}}));
  EXPECT_TRUE(next->evaluate({{dataVar, true}, {stateVar, false}}));
  EXPECT_TRUE(next->evaluate({{dataVar, false}, {stateVar, true}}));
  EXPECT_FALSE(next->evaluate({{dataVar, true}, {stateVar, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPreservesClearPresetZeroValue) {
  using Value = SNLDesignModeling::SequentialState::ClearPresetValue;
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model =
      createResetSetSequentialModel(primitives, "SEQ_RST_SET_ZERO", Value::Zero);
  auto* top = createResetSetSequentialTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  ASSERT_FALSE(extracted.hasUnsupportedFeatures());
  const auto stateKey = extracted.stateBits.front();
  const auto inKey = findKeyByDisplayName(extracted, "in[0]");
  const auto rstKey = findKeyByDisplayName(extracted, "rst[0]");
  const auto setKey = findKeyByDisplayName(extracted, "set[0]");
  auto* expr = extracted.nextStateExprByStateKey.at(stateKey);
  EXPECT_FALSE(expr->evaluate(
      {{extracted.inputVarByKey.at(inKey), true},
       {extracted.inputVarByKey.at(rstKey), true},
       {extracted.inputVarByKey.at(setKey), true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsInvalidSequentialExpression) {
  expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression::InvalidRoot,
      "Invalid Naja sequential expression");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsUnmappedSequentialTerminal) {
  expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression::UnmappedTerminal,
      "references an unmapped terminal");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsUnmappedSequentialState) {
  expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression::UnmappedState,
      "references an unmapped state");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsStateWithoutModelableOutput) {
  expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression::StateWithoutOutput,
      "state without a modelable output");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractRejectsOutOfRangeSequentialOperand) {
  expectMalformedSequentialExpressionUnsupported(
      MalformedSequentialExpression::OutOfRangeOperand,
      "operand is out of range");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsUnsupportedOutputFunction) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  SNLDesignModeling::BooleanExpression outputFunction;
  outputFunction.root = outputFunction.addConstant(false);
  sequentialModel.outputs.front().function = std::move(outputFunction);
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  expectOpaqueOutputSkipWithReason(
      extracted, "Unsupported Naja sequential output function");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractKeepsIndependentSequentialOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model =
      createIndependentSequentialOutputModel(primitives, "SEQ_GOOD_BAD");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  SNLDesignModeling::BooleanExpression invalidBadTransition;
  invalidBadTransition.addTerm(model->getScalarTerm(NLName("D_BAD")));
  sequentialModel.states[1].nextState = std::move(invalidBadTransition);
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createIndependentSequentialOutputTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  const auto goodOutput = findKeyByDisplayName(extracted, "good[0]");
  const auto badOutput = findKeyByDisplayName(extracted, "bad[0]");
  const auto goodState = findKeyByDisplayName(extracted, "ff0.GOOD[0]");
  const auto badState = findKeyByDisplayName(extracted, "ff0.BAD[0]");
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs, std::vector<SignalKey>{goodOutput});
  EXPECT_EQ(extracted.skippedObservedOutputs, std::vector<SignalKey>{badOutput});
  EXPECT_NE(
      std::find(extracted.stateBits.begin(), extracted.stateBits.end(), goodState),
      extracted.stateBits.end());
  EXPECT_EQ(extracted.inputVarByKey.find(badState),
            extracted.inputVarByKey.end());
  EXPECT_NE(extracted.nextStateExprByStateKey.find(goodState),
            extracted.nextStateExprByStateKey.end());
  const auto skip = extracted.connectivitySkipInfoByKey.find(badOutput);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_NE(skip->second.detail.find("pin `BAD[0]`"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Invalid Naja sequential expression"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractKeepsModeledOutputBesideOpaqueLatchOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model =
      createIndependentSequentialOutputModel(primitives, "MIXED_FF_LATCH");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  sequentialModel.states.pop_back();
  sequentialModel.outputs.pop_back();
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createIndependentSequentialOutputTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  const auto goodOutput = findKeyByDisplayName(extracted, "good[0]");
  const auto badOutput = findKeyByDisplayName(extracted, "bad[0]");
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs, std::vector<SignalKey>{goodOutput});
  EXPECT_EQ(extracted.skippedObservedOutputs, std::vector<SignalKey>{badOutput});
  const auto skip = extracted.connectivitySkipInfoByKey.find(badOutput);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_NE(skip->second.detail.find("pin `BAD[0]`"), std::string::npos);
  EXPECT_NE(skip->second.detail.find("Missing Naja sequential output model"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractPropagatesOpaqueSequentialDependency) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model =
      createIndependentSequentialOutputModel(primitives, "SEQ_GOOD_BAD_DEP");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  using Operator = SNLDesignModeling::BooleanExpression::Operator;
  SNLDesignModeling::BooleanExpression dependentGoodTransition;
  const auto goodData = dependentGoodTransition.addTerm(
      model->getScalarTerm(NLName("D_GOOD")));
  const auto badState = dependentGoodTransition.addState(1);
  dependentGoodTransition.root = dependentGoodTransition.addOperation(
      Operator::And, {goodData, badState});
  sequentialModel.states[0].nextState = std::move(dependentGoodTransition);
  SNLDesignModeling::BooleanExpression invalidBadTransition;
  invalidBadTransition.addTerm(model->getScalarTerm(NLName("D_BAD")));
  sequentialModel.states[1].nextState = std::move(invalidBadTransition);
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createIndependentSequentialOutputTop(library, "top", model);

  const auto extracted = SequentialDesignModel::extract(top);

  const auto goodOutput = findKeyByDisplayName(extracted, "good[0]");
  const auto badOutput = findKeyByDisplayName(extracted, "bad[0]");
  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_TRUE(extracted.observedOutputs.empty());
  EXPECT_EQ(extracted.skippedObservedOutputs.size(), 2u);
  for (const auto& output : {goodOutput, badOutput}) {
    const auto skip = extracted.connectivitySkipInfoByKey.find(output);
    ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
    EXPECT_NE(skip->second.detail.find("pin `BAD[0]`"), std::string::npos);
  }
  EXPECT_NE(
      extracted.connectivitySkipInfoByKey.at(goodOutput).detail.find(
          "Naja sequential expression depends on opaque internal cell"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecNetlistChecksPropagatesSequentialStateAndControlDependencies) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model =
      createIndependentSequentialOutputModel(primitives, "SEQ_DEP_COVERAGE");
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);

  auto* foreignModel = SNLDesign::create(
      primitives, SNLDesign::Type::Primitive, NLName("FOREIGN_SEQ_METADATA"));
  auto* foreignInput = SNLScalarTerm::create(
      foreignModel, SNLTerm::Direction::Input, NLName("A"));
  auto* foreignOutput = SNLScalarTerm::create(
      foreignModel, SNLTerm::Direction::Output, NLName("Y"));
  using Expression = SNLDesignModeling::BooleanExpression;
  using Operator = Expression::Operator;
  Expression nextState;
  const auto data =
      nextState.addTerm(model->getScalarTerm(NLName("D_GOOD")));
  const auto foreign = nextState.addTerm(foreignInput);
  const auto badState = nextState.addState(1);
  const auto unmappedState = nextState.addState(99);
  nextState.root = nextState.addOperation(
      Operator::Or, {data, foreign, badState, badState, unmappedState});
  sequentialModel.states[0].nextState = std::move(nextState);
  sequentialModel.states[0].clear = Expression{};
  sequentialModel.states[0].preset = makeSequentialTermExpression(
      model->getScalarTerm(NLName("D_BAD")));
  sequentialModel.outputs.push_back(
      {foreignOutput, makeSequentialStateExpression(0)});
  sequentialModel.outputs.push_back(
      {model->getScalarTerm(NLName("BAD")),
       makeSequentialStateExpression(99)});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createIndependentSequentialOutputTop(library, "top", model);

  detail::ScopedDnlContextForTest dnlContext(top);
  auto* dnl = dnlContext.dnl();
  const auto badStateTerm =
      detail::findTermByDisplayNameForTest(dnl, "ff0.BAD[0]");
  const auto goodStateTerm =
      detail::findTermByDisplayNameForTest(dnl, "ff0.GOOD[0]");
  ASSERT_TRUE(badStateTerm.has_value());
  ASSERT_TRUE(goodStateTerm.has_value());

  const SecNetlistChecks checks(dnl);
  const auto reached = checks.findTopOutputsReachedByOpaqueTerminals(
      {{*badStateTerm, "opaque BAD"}, {*badStateTerm, "opaque BAD"}});
  std::vector<std::string> reachedNames;
  for (const auto& output : reached) {
    reachedNames.push_back(detail::getTerminalDisplayNameForTest(
        dnl->getDNLTerminalFromID(output.topOutputTermID)));
    EXPECT_EQ(output.source.detail, "opaque BAD");
  }
  std::sort(reachedNames.begin(), reachedNames.end());
  EXPECT_EQ(reachedNames,
            (std::vector<std::string>{"bad[0]", "good[0]"}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractIgnoresOutputFromAnotherPrimitive) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_STATEN", "STATE", "STATEN");
  auto* foreignModel = SNLDesign::create(
      primitives, SNLDesign::Type::Primitive, NLName("FOREIGN"));
  auto* foreignOutput = SNLScalarTerm::create(
      foreignModel, SNLTerm::Direction::Output, NLName("Q"));
  auto sequentialModel = SNLDesignModeling::getSequentialModel(model);
  sequentialModel.outputs.push_back(
      {foreignOutput, makeSequentialStateExpression(0)});
  SNLDesignModeling::setSequentialModel(model, sequentialModel);
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs.size(), 2u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractIgnoresUnreferencedStateWithoutPhysicalOutput) {
  expectUnreferencedSequentialStateWithoutOutputIgnored();
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsSharedScalarDataForMultiOutputPrimitive) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_ALT", "STATE", "ALT");
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "ALT");

  const auto extracted = SequentialDesignModel::extract(top);

  expectOpaqueOutputSkipWithReason(
      extracted, "multiple independent state outputs");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractSkipsSharedScalarDataForQAndUnrelatedOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_Q_ALT", "Q", "ALT");
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "Q", "ALT");

  const auto extracted = SequentialDesignModel::extract(top);

  expectOpaqueOutputSkipWithReason(
      extracted, "multiple independent state outputs");
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractBuildsConeThenSkipsUnsupportedPrimitiveInfo) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_ALT", "STATE", "ALT");
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "ALT");

  ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  testing::internal::CaptureStderr();
  const auto extracted = SequentialDesignModel::extract(top);
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  expectOpaqueOutputSkipWithReason(
      extracted, "multiple independent state outputs");
  EXPECT_NE(
      stderrOutput.find("SEC diag: extract(top) collect begin"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("SEC diag: extract(top) build begin"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelExtractFindsPrimaryStateOutputWhenComplementAppearsFirst) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createComplementFirstSequentialModel(
      primitives, "DFF_STATEN_STATE", "STATE", "STATEN");
  auto* top = createSequentialOutputPairTop(
      library, "top", model, "STATE", "STATEN");

  const auto extracted = SequentialDesignModel::extract(top);

  EXPECT_FALSE(extracted.hasUnsupportedFeatures());
  ASSERT_EQ(extracted.complementedStateRelations.size(), 1u);
  EXPECT_EQ(
      extracted.complementedStateRelations.front().primaryKey,
      extracted.stateBits.front());
}

TEST_F(SequentialEquivalenceStrategyTests,
       MismatchedObservedOutputNamesThrow) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createNamedOutputDffTop(library, "top0", invModel, "out0");
  auto* top1 = createNamedOutputDffTop(library, "top1", invModel, "out1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  EXPECT_THROW(static_cast<void>(strategy.run(1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MismatchedObservedOutputCountsThrow) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createNamedOutputDffTop(library, "top0", invModel, "out");
  auto* top1 = createExtraOutputDffTop(library, "top1", invModel);

  auto strategy = makeBinarySecStrategy(top0, top1);
  EXPECT_THROW(static_cast<void>(strategy.run(1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MismatchedInputNamesThrow) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createNamedInputDffTop(library, "top0", invModel, "in0");
  auto* top1 = createNamedInputDffTop(library, "top1", invModel, "in1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  EXPECT_THROW(static_cast<void>(strategy.run(1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       MismatchedInputCountsThrow) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createNamedInputDffTop(library, "top0", invModel, "in");
  auto* top1 = createExtraInputDffTop(library, "top1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  EXPECT_THROW(static_cast<void>(strategy.run(1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       UnsupportedReasonsFromBothDesignsAreJoined) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* unsupportedModel = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_ALT", "STATE", "ALT");
  auto* top0 = createSequentialOutputPairTop(
      library, "top0", unsupportedModel, "STATE", "ALT");
  auto* top1 = createSequentialOutputPairTop(
      library, "top1", unsupportedModel, "STATE", "ALT");

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(1);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_FALSE(result.reason.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       StrategyStillChecksTopOutputAlignmentAfterOpaqueConeSkipping) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* unsupportedModel = createNamedComplementSequentialModel(
      primitives, "DFF_STATE_ALT", "STATE", "ALT");
  auto* invModel = createInvModel(primitives);
  auto* top0 = createSequentialOutputPairTop(
      library, "top0", unsupportedModel, "STATE", "ALT");
  auto* top1 = createDffTop(library, "top1", invModel, false, false);

  auto strategy = makeBinarySecStrategy(top0, top1);
  EXPECT_THROW(static_cast<void>(strategy.run(1)), std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       EquivalentDesignsProveSecOnAnOutputBehindARegisterOnANetWithoutADriver) {
  // The register behind `bad` loads a net without a driver. SEC reads the
  // unknown value of that net at the pin, as it does behind a gate: the
  // output is compared, proved on three-valued values, and named as never
  // seen with a known value.
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top0 = createPartialCoverageNoDriverTop(library, "top0");
  auto* top1 = createPartialCoverageNoDriverTop(library, "top1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.totalOutputs, 2u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
  EXPECT_TRUE(result.resetUnanchoredSkippedOutputs.empty());
  EXPECT_EQ(result.outputsProvedOnUnknownState, 1u);
  EXPECT_EQ(result.outputsNeverSeenKnown, std::vector<std::string>{"bad[0]"});
}

TEST_F(SequentialEquivalenceStrategyTests,
       EquivalentDesignsProveSecWhenOnlyOneDesignHasTheNetWithoutADriver) {
  // As above with a driven register in design 1: a value that is unknown in
  // one design is no difference against a known value in the other.
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top0 = createPartialCoverageNoDriverTop(library, "top0");
  auto* top1 = createPartialCoverageDrivenTop(library, "top1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 2u);
  EXPECT_EQ(result.totalOutputs, 2u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
  EXPECT_EQ(result.outputsProvedOnUnknownState, 1u);
  EXPECT_EQ(result.outputsNeverSeenKnown, std::vector<std::string>{"bad[0]"});
}

TEST_F(SequentialEquivalenceStrategyTests,
       EquivalentDesignsCanProveSecOnCoveredOutputsOnlyAfterMultiDriverSkipping) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createPartialCoverageMultiDriverTop(library, "top0", invModel);
  auto* top1 = createPartialCoverageMultiDriverTop(library, "top1", invModel);

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 2u);
  ASSERT_EQ(result.skippedObservedOutputs.size(), 1u);
  EXPECT_NE(result.skippedObservedOutputs.front().find("bad[0]"), std::string::npos);
  EXPECT_NE(result.skippedObservedOutputs.front().find("multi-driver"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       EquivalentDesignsCanProveSecOnCoveredOutputsOnlyAfterLogicalLoopSkipping) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top0 = createPartialCoverageLogicalLoopTop(library, "top0");
  auto* top1 = createPartialCoverageLogicalLoopTop(library, "top1");

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 2u);
  ASSERT_EQ(result.skippedObservedOutputs.size(), 1u);
  EXPECT_NE(result.skippedObservedOutputs.front().find("bad[0]"), std::string::npos);
  EXPECT_NE(
      result.skippedObservedOutputs.front().find("logical-loop"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       UninitializedDffDesignsReportTopBoundarySurface) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createDffTop(library, "top0", invModel, false, false);
  auto* top1 = createDffTop(library, "top1", invModel, false, false);

  auto strategy = makeBinarySecStrategy(top0, top1, SecEngine::KInduction);
  const auto result = strategy.run(2);

  auto hasRole = [&](const char* design, const char* signal, const char* role) {
    return std::any_of(
        result.extractedBoundaryReports.begin(),
        result.extractedBoundaryReports.end(),
        [&](const ExtractedBoundaryReportEntry& entry) {
          return entry.design == design && entry.signal == signal &&
                 std::find(entry.roles.begin(), entry.roles.end(), role) !=
                     entry.roles.end();
        });
  };

  // The output reads a flop without a start value: it is proved on
  // three-valued values.
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_TRUE(hasRole("design0", "clk[0]", "top_input"));
  EXPECT_TRUE(hasRole("design0", "in[0]", "top_input"));
  EXPECT_TRUE(hasRole("design0", "out[0]", "top_output"));
  EXPECT_TRUE(hasRole("design1", "clk[0]", "top_input"));
  EXPECT_TRUE(hasRole("design1", "in[0]", "top_input"));
  EXPECT_TRUE(hasRole("design1", "out[0]", "top_output"));
}

TEST_F(SequentialEquivalenceStrategyTests,
       GenericOpaqueCellSkipsOnlyItsTopLevelOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top0 = createOpaqueBoundaryTop(library, "top0", opaqueModel);
  auto* top1 = createOpaqueBoundaryTop(library, "top1", opaqueModel);

  const auto extracted = SequentialDesignModel::extract(top0);
  const auto opaqueOutput =
      findKeyByDisplayName(extracted, "opaque0.Y[0]");
  EXPECT_EQ(extracted.inputVarByKey.find(opaqueOutput),
            extracted.inputVarByKey.end());

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 2u);
  ASSERT_EQ(result.skippedObservedOutputs.size(), 1u);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 1u);
  const auto& report = result.opaqueCellSkippedOutputs.front();
  EXPECT_NE(report.find("out[0]"), std::string::npos);
  EXPECT_NE(report.find("opaque0"), std::string::npos);
  EXPECT_NE(report.find("OPAQUE"), std::string::npos);
  EXPECT_NE(report.find("Y[0]"), std::string::npos);
  EXPECT_NE(report.find("no initialized combinational truth table"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       OpaqueConeFollowsOnlyOutputsDependentOnReachedInput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* muxModel = NLDB0::getOrCreateMux2(2);
  auto* top0 = createOpaqueIndependentOutputTop(
      library, "top0", opaqueModel, muxModel);
  auto* top1 = createOpaqueIndependentOutputTop(
      library, "top1", opaqueModel, muxModel);

  const auto extracted = SequentialDesignModel::extract(top0);
  const auto good = findKeyByDisplayName(extracted, "good[0]");
  const auto bad = findKeyByDisplayName(extracted, "bad[0]");
  EXPECT_EQ(extracted.observedOutputs, std::vector<SignalKey>{good});
  EXPECT_EQ(extracted.skippedObservedOutputs, std::vector<SignalKey>{bad});
  const auto skip = extracted.connectivitySkipInfoByKey.find(bad);
  ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
  EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
  EXPECT_NE(skip->second.detail.find("opaque0"), std::string::npos);

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 2u);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 1u);
  EXPECT_NE(
      result.opaqueCellSkippedOutputs.front().find("bad[0]"),
      std::string::npos);
  EXPECT_EQ(
      result.opaqueCellSkippedOutputs.front().find("good[0]"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SNLLogicCloudReportsMissingSequentialModelAtStrictBoundary) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* model = createNoDataSequentialModel(primitives, "SEQ_NO_MODEL");
  auto* top = createNoDataSequentialTop(library, "top", model);

  const auto skipped =
      buildStrictOpaqueOutputForTest(top, "ff0.Q[0]", "out[0]");
  ASSERT_TRUE(skipped.has_value());
  EXPECT_EQ(
      skipped->reason,
      KEPLER_FORMAL::BuildPrimaryOutputClauses::SkippedOutputReason::
          OpaqueInternal);
  EXPECT_NE(skipped->detail.find("Missing Naja sequential model"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SNLLogicCloudReportsUnsupportedLatchAtStrictBoundary) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createDirectLatchTop(library, "top", NLDB0::getDLatch());

  const auto skipped =
      buildStrictOpaqueOutputForTest(top, "latch0.Q[0]", "out[0]");
  ASSERT_TRUE(skipped.has_value());
  EXPECT_NE(skipped->detail.find(
                "Naja latch sequential models are not supported by SEC"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SNLLogicCloudReportsUnusableFlipFlopOutputAtStrictBoundary) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* top = createDffTop(library, "top", nullptr, false, false);

  const auto skipped =
      buildStrictOpaqueOutputForTest(top, "ff0.Q[0]", "out[0]");
  ASSERT_TRUE(skipped.has_value());
  EXPECT_NE(skipped->detail.find("sequential output has no usable SEC model"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SNLLogicCloudStopsWhenOpaqueTerminalIsReachedInsideCone) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top = createOpaqueIndependentOutputTop(
      library, "top", opaqueModel, NLDB0::getOrCreateMux2(2));

  const auto skipped =
      buildStrictOpaqueOutputForTest(top, "opaque0.Y[0]", "bad[0]");
  ASSERT_TRUE(skipped.has_value());
  EXPECT_NE(skipped->detail.find("opaque0"), std::string::npos);
  EXPECT_NE(skipped->detail.find(
                "no initialized combinational truth table or usable sequential model"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       LateOpaqueSequentialDependencySkipsOnlyReachedOutputs) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* opaqueModel = createOpaqueLeafModel(primitives);
  auto* top0 = createLateOpaqueSequentialDependencyTop(
      library, "top0", opaqueModel);
  auto* top1 = createLateOpaqueSequentialDependencyTop(
      library, "top1", opaqueModel);

  const auto extracted = SequentialDesignModel::extract(top0);
  const auto good = findKeyByDisplayName(extracted, "good[0]");
  const auto bad0 = findKeyByDisplayName(extracted, "bad0[0]");
  const auto bad1 = findKeyByDisplayName(extracted, "bad1[0]");
  EXPECT_EQ(extracted.observedOutputs, std::vector<SignalKey>{good});
  EXPECT_EQ(
      extracted.skippedObservedOutputs,
      (std::vector<SignalKey>{bad0, bad1}));
  for (const auto& output : {bad0, bad1}) {
    const auto skip = extracted.connectivitySkipInfoByKey.find(output);
    ASSERT_NE(skip, extracted.connectivitySkipInfoByKey.end());
    EXPECT_EQ(skip->second.origin, ConnectivitySkipOrigin::OpaqueInternal);
    EXPECT_NE(skip->second.detail.find("opaque0"), std::string::npos);
    EXPECT_NE(skip->second.detail.find("Y[0]"), std::string::npos);
  }

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 3u);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 2u);
  for (const auto& report : result.opaqueCellSkippedOutputs) {
    EXPECT_NE(report.find("opaque0"), std::string::npos);
    EXPECT_NE(report.find("Y[0]"), std::string::npos);
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       UnobservedOpaqueStateChainIsExcludedFromSecModel) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* opaqueModel =
      createNoDataSequentialModel(primitives, "OPAQUE_CLOCK_STATE");
  auto* top0 = createUnobservedOpaqueClockStateChainTop(
      library, "top0", opaqueModel);
  auto* top1 = createUnobservedOpaqueClockStateChainTop(
      library, "top1", opaqueModel);

  const auto extracted = SequentialDesignModel::extract(top0);
  ASSERT_FALSE(extracted.hasUnsupportedFeatures());
  EXPECT_EQ(extracted.observedOutputs.size(), 1u);
  EXPECT_TRUE(extracted.skippedObservedOutputs.empty());
  EXPECT_TRUE(extracted.stateBits.empty());

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialCellWithoutModelSkipsOnlyItsTopLevelOutput) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* unsupportedModel = createNoDataSequentialModel(primitives, "SEQ_NO_D");
  auto* top0 =
      createUnsupportedPrimitiveCoverageTop(library, "top0", unsupportedModel);
  auto* top1 =
      createUnsupportedPrimitiveCoverageTop(library, "top1", unsupportedModel);

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::PartiallyProved);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 2u);
  ASSERT_EQ(result.skippedObservedOutputs.size(), 1u);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 1u);
  const auto& report = result.opaqueCellSkippedOutputs.front();
  EXPECT_NE(report.find("bad[0]"), std::string::npos);
  EXPECT_NE(report.find("ff0"), std::string::npos);
  EXPECT_NE(report.find("SEQ_NO_D"), std::string::npos);
  EXPECT_NE(report.find("Q[0]"), std::string::npos);
  EXPECT_NE(report.find("Missing Naja sequential model"), std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       AllOpaqueTopLevelOutputsReturnUnsupported) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* unsupportedModel = createNoDataSequentialModel(primitives, "SEQ_NO_D");
  auto* top0 = createNoDataSequentialTop(library, "top0", unsupportedModel);
  auto* top1 = createNoDataSequentialTop(library, "top1", unsupportedModel);

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Unsupported);
  EXPECT_EQ(result.coveredOutputs, 0u);
  EXPECT_EQ(result.totalOutputs, 1u);
  ASSERT_EQ(result.skippedObservedOutputs.size(), 1u);
  ASSERT_EQ(result.opaqueCellSkippedOutputs.size(), 1u);
  EXPECT_NE(result.reason.find("No aligned observed outputs remain"),
            std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       ModeledCombinationalCellVerifiesAllOutputsWithoutOpaqueSkips) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createCombinationalInvTop(library, "top0", invModel);
  auto* top1 = createCombinationalInvTop(library, "top1", invModel);

  auto strategy = makeBinarySecStrategy(top0, top1);
  const auto result = strategy.run(2);

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_EQ(result.coveredOutputs, 1u);
  EXPECT_EQ(result.totalOutputs, 1u);
  EXPECT_TRUE(result.skippedObservedOutputs.empty());
  EXPECT_TRUE(result.opaqueCellSkippedOutputs.empty());
}

TEST_F(SequentialEquivalenceStrategyTests,
       DiagnosticModePrintsStrategyAndExtractionProgress) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createDffTop(library, "top0", invModel, false, false);
  auto* top1 = createDffTop(library, "top1", invModel, false, false);

  ScopedEnvVar secDiag("KEPLER_SEC_DIAG", "1");
  ScopedEnvVar pdrStats("KEPLER_SEC_PDR_STATS", "1");
  testing::internal::CaptureStdout();
  testing::internal::CaptureStderr();
  SequentialEquivalenceStrategy strategy(
      top0,
      top1,
      KEPLER_FORMAL::Config::SolverType::KISSAT,
      SecEngine::Pdr,
      SecEncoding::DualRailSteady);
  // Without the passes, so that the output is left for the engine.
  strategy.setInternalRelationOptions({false, false});
  const auto result = strategy.run(3);
  const std::string stdoutOutput = testing::internal::GetCapturedStdout();
  const std::string stderrOutput = testing::internal::GetCapturedStderr();

  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Equivalent);
  EXPECT_NE(stderrOutput.find("SEC diag: start run"), std::string::npos);
  EXPECT_NE(
      stderrOutput.find("SEC diag: extract(top0) collect begin"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("SEC diag: entering pdr engine"),
      std::string::npos);
  EXPECT_NE(
      stderrOutput.find("singleton CaDiCaL cumulative budget"),
      std::string::npos);
  EXPECT_NE(stdoutOutput.find("SEC diag: aligned_inputs="), std::string::npos);
  EXPECT_NE(
      stdoutOutput.find("SEC summary: encoding=dual_rail_steady"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       StrongerInductionInvariantClosesOutputOnlySecAtOneStep) {
  KInductionProblem problem;
  problem.observedOutputNames = {"out"};
  problem.state0Symbols = {2, 3};
  problem.state1Symbols = {4, 5};
  problem.allSymbols = {2, 3, 4, 5};
  problem.observedOutputExprs0 = {BoolExpr::Var(2)};
  problem.observedOutputExprs1 = {BoolExpr::Var(4)};
  problem.transitions0 = {{2, BoolExpr::Var(3)}, {3, BoolExpr::Var(3)}};
  problem.transitions1 = {{4, BoolExpr::Var(5)}, {5, BoolExpr::Var(5)}};
  problem.initialCondition = BoolExpr::And(
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(2)), BoolExpr::Not(BoolExpr::Var(3))),
      BoolExpr::And(BoolExpr::Not(BoolExpr::Var(4)), BoolExpr::Not(BoolExpr::Var(5))));
  problem.initializedStateCount = 4;
  problem.totalStateCount = 4;
  problem.property =
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4)));
  problem.bad = BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4));
  problem.description = "output-only SEC needs a stronger invariant";

  KInductionEngine withoutInvariant(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto withoutInvariantResult = withoutInvariant.run(1);
  EXPECT_EQ(withoutInvariantResult.status, KInductionStatus::Inconclusive);

  problem.inductionProperty = BoolExpr::And(
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(2), BoolExpr::Var(4))),
      BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(3), BoolExpr::Var(5))));
  problem.inductionBad = BoolExpr::Not(problem.inductionProperty);

  KInductionEngine withInvariant(
      problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto withInvariantResult = withInvariant.run(1);
  EXPECT_EQ(withInvariantResult.status, KInductionStatus::Equivalent);
  EXPECT_EQ(withInvariantResult.bound, 1u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionBatchedOutputsCombineInconclusiveSlices) {
  KInductionProblem problem;
  problem.state0Symbols = {2};
  problem.allSymbols = {2};
  problem.initialCondition = BoolExpr::Not(BoolExpr::Var(2));
  problem.initialStateAssignments = {{2, false}};
  problem.initializedStateCount = 1;
  problem.totalStateCount = 1;
  problem.transitions0 = {{2, BoolExpr::Var(2)}};
  for (size_t i = 0; i < 33; ++i) {
    problem.observedOutputs.push_back(makeSignalKey("batched_inconclusive_" + std::to_string(i)));
    problem.observedOutputNames.push_back("out_" + std::to_string(i));
    problem.observedOutputExprs0.push_back(BoolExpr::Var(2));
    problem.observedOutputExprs1.push_back(BoolExpr::Var(2));
  }
  problem.property = BoolExpr::createTrue();
  problem.bad = BoolExpr::createFalse();

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(0);

  EXPECT_EQ(result.status, KInductionStatus::Inconclusive);
  EXPECT_EQ(result.bound, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       KInductionBatchedOutputsReturnDifferentSlice) {
  KInductionProblem problem;
  for (size_t i = 0; i < 33; ++i) {
    problem.observedOutputs.push_back(makeSignalKey("batched_different_" + std::to_string(i)));
    problem.observedOutputNames.push_back("out_" + std::to_string(i));
    problem.observedOutputExprs0.push_back(i == 0 ? BoolExpr::createFalse()
                                                  : BoolExpr::createTrue());
    problem.observedOutputExprs1.push_back(BoolExpr::createTrue());
  }
  problem.property = BoolExpr::createFalse();
  problem.bad = BoolExpr::createTrue();

  KInductionEngine engine(problem, KEPLER_FORMAL::Config::SolverType::KISSAT);
  const auto result = engine.run(0);

  EXPECT_EQ(result.status, KInductionStatus::Different);
  ASSERT_TRUE(result.witness.has_value());
  EXPECT_EQ(result.witness->badFrame, 0u);
}

TEST_F(SequentialEquivalenceStrategyTests,
       UnpublishedInternalSupportIsRejectedDuringSecRemap) {
  SequentialDesignModel model0;
  SequentialDesignModel model1;
  const SignalKey out = makeSignalKey("privateSupportOut");
  const SignalKey out0 = out;
  const SignalKey out1 = out;
  model0.topOutputKeys = {out0};
  model0.allObservedOutputs = {out0};
  model0.observedOutputs = {out0};
  model0.displayNameByKey.emplace(out0, "out[0]");
  model0.observedOutputExprByKey.emplace(out0, BoolExpr::Var(42));

  model1.topOutputKeys = {out1};
  model1.allObservedOutputs = {out1};
  model1.observedOutputs = {out1};
  model1.displayNameByKey.emplace(out1, "out[0]");
  model1.observedOutputExprByKey.emplace(out1, BoolExpr::Var(42));

  auto strategy = makeBinaryExtractedSecStrategy(SecEngine::Imc);
  EXPECT_THROW(
      static_cast<void>(strategy.runExtractedModels(model0, model1, 1)),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelDetailHelpersCoverNextStateErrors) {
  const std::unordered_map<naja::DNL::DNLID, BoolExpr*> outputExprByTerm = {
      {11, BoolExpr::Var(7)},
      {12, BoolExpr::Var(8)},
      {13, BoolExpr::Var(9)},
  };

  EXPECT_THROW(
      detail::buildNextStateExprForTest(5, {{"D", 11}}, {2, 3}, outputExprByTerm),
      std::runtime_error);
  EXPECT_THROW(
      detail::buildNextStateExprForTest(0, {{"D", 11}}, {1}, outputExprByTerm),
      std::runtime_error);
  EXPECT_THROW(
      detail::buildNextStateExprForTest(0, {}, {2}, outputExprByTerm),
      std::runtime_error);
  auto* resetSetExpr = detail::buildNextStateExprForTest(
      0, {{"D", 11}, {"R", 12}, {"S", 13}}, {2}, outputExprByTerm);
  EXPECT_FALSE(
      resetSetExpr->evaluate({{2, true}, {7, true}, {8, true}, {9, false}}));
  EXPECT_TRUE(
      resetSetExpr->evaluate({{2, true}, {7, false}, {8, false}, {9, true}}));
  EXPECT_TRUE(
      resetSetExpr->evaluate({{2, false}, {7, false}, {8, true}, {9, true}}));
  auto* holdExpr = detail::buildNextStateExprForTest(
      0, {{"D", 11}, {"E", 12}, {"RN", 13}}, {2}, outputExprByTerm);
  EXPECT_FALSE(holdExpr->evaluate({{2, true}, {7, true}, {8, true}, {9, false}}));
  EXPECT_TRUE(holdExpr->evaluate({{2, false}, {7, true}, {8, true}, {9, true}}));
  EXPECT_TRUE(holdExpr->evaluate({{2, true}, {7, false}, {8, false}, {9, true}}));
  auto* setExpr = detail::buildNextStateExprForTest(
      0, {{"D", 11}, {"S", 12}}, {2}, outputExprByTerm);
  EXPECT_TRUE(setExpr->evaluate({{2, false}, {7, false}, {8, true}}));
  EXPECT_FALSE(setExpr->evaluate({{2, false}, {7, false}, {8, false}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprVariableRemapRejectsUnsupportedOperator) {
  BoolExpr invalidExpr;

  EXPECT_THROW(
      static_cast<void>(remapBoolExprVariables(&invalidExpr, {})),
      std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprVariableRemapPreservesIdentitySubtrees) {
  BoolExpr* left = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));
  BoolExpr* right = BoolExpr::Or(BoolExpr::Var(4), BoolExpr::Var(5));
  BoolExpr* root = BoolExpr::Xor(left, right);

  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  EXPECT_EQ(
      remapBoolExprVariables(
          root, {{2, 2}, {3, 3}, {4, 4}, {5, 5}}, memo),
      root);

  memo.clear();
  BoolExpr* remapped =
      remapBoolExprVariables(root, {{2, 2}, {3, 6}, {4, 4}, {5, 5}}, memo);
  EXPECT_NE(remapped, root);
  EXPECT_NE(remapped->getLeft(), left);
  // The rebuilt parent may be canonicalized by the global BoolExpr cache when
  // this test runs after other large SEC tests. The remapper contract is that
  // unchanged sub-DAGs are preserved in the memo before parent construction.
  ASSERT_NE(memo.find(right), memo.end());
  EXPECT_EQ(memo.at(right), right);
}

TEST_F(SequentialEquivalenceStrategyTests,
       BoolExprVariableRemapCanReuseBatchMemoForSharedCones) {
  BoolExpr* shared = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));
  BoolExpr* firstRoot = BoolExpr::Or(shared, BoolExpr::Var(4));
  BoolExpr* secondRoot = BoolExpr::Xor(shared, BoolExpr::Var(5));

  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  static_cast<void>(
      remapBoolExprVariables(firstRoot, {{2, 7}, {3, 8}, {4, 4}}, memo));
  ASSERT_NE(memo.find(shared), memo.end());
  BoolExpr* remappedShared = memo.at(shared);

  // Dependency materialization remaps many output formulas from one builder
  // batch. Reusing the memo across outputs is safe because the variable map is
  // fixed, and it keeps large shared cones from being rebuilt repeatedly.
  static_cast<void>(
      remapBoolExprVariables(secondRoot, {{2, 7}, {3, 8}, {5, 5}}, memo));
  ASSERT_NE(memo.find(shared), memo.end());
  EXPECT_EQ(memo.at(shared), remappedShared);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialDesignModelDetailSelectsRequiredBuilderOutputs) {
  const auto requiredOutputs = detail::selectRequiredBuilderOutputsForTest(
      {10, 11, 12, 13, 14},
      {10, 14},
      {12, 13, 13},
      {14});
  EXPECT_EQ(
      requiredOutputs,
      (std::vector<naja::DNL::DNLID>{10, 12, 13}));

}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialEquivalenceStrategyDetailFormattingHelpersCoverFallbackPaths) {
  EXPECT_EQ(detail::formatStringListForTest({}, 3), "<none>");
  EXPECT_EQ(
      detail::formatStringListForTest({"a", "b", "c"}, 2),
      "a, b, ... +1 more");

  EXPECT_NE(
      detail::formatConeLevelsForTest({}).find("<no traced cone terms>"),
      std::string::npos);

  std::vector<std::vector<std::string>> levels;
  for (size_t level = 0; level < 13; ++level) {
    std::vector<std::string> levelTerms;
    for (size_t term = 0; term < 13; ++term) {
      levelTerms.push_back(
          "term_" + std::to_string(level) + "_" + std::to_string(term));
    }
    levels.push_back(std::move(levelTerms));
  }
  const auto formattedLevels = detail::formatConeLevelsForTest(levels);
  EXPECT_NE(formattedLevels.find("... +1 more trace steps"), std::string::npos);
  EXPECT_NE(formattedLevels.find("... +1 more"), std::string::npos);

  KInductionResult noWitnessResult;
  EXPECT_TRUE(detail::formatCounterexampleWitnessForTest(
                  noWitnessResult, {}, {}, nullptr, nullptr)
                  .empty());

  KInductionResult emptyTraceResult;
  emptyTraceResult.witness = KInductionResult::CounterexampleWitness{
      .badFrame = 2,
      .inputTrace = {},
      .outputMismatches = {{"ghost[0]", true, false}},
  };
  const auto emptyTraceText = detail::formatCounterexampleWitnessForTest(
      emptyTraceResult, {}, {}, nullptr, nullptr);
  EXPECT_NE(emptyTraceText.find("Input trace: <none>"), std::string::npos);
  EXPECT_NE(emptyTraceText.find("Cone traceback unavailable:"), std::string::npos);

  KInductionResult noEnvTraceResult;
  noEnvTraceResult.witness = KInductionResult::CounterexampleWitness{
      .badFrame = 1,
      .inputTrace = {{{0, {}}}},
      .outputMismatches = {{"ghost[0]", false, true}},
  };
  const auto noEnvTraceText = detail::formatCounterexampleWitnessForTest(
      noEnvTraceResult, {}, {}, nullptr, nullptr);
  EXPECT_NE(
      noEnvTraceText.find("<no environment inputs>"),
      std::string::npos);

  KInductionResult noMismatchTraceResult;
  noMismatchTraceResult.witness = KInductionResult::CounterexampleWitness{
      .badFrame = 1,
      .inputTrace = {{{0, {{"in[0]", true}}}}},
      .outputMismatches = {},
  };
  const auto noMismatchTraceText = detail::formatCounterexampleWitnessForTest(
      noMismatchTraceResult, {}, {}, nullptr, nullptr);
  EXPECT_EQ(
      noMismatchTraceText.find("Traceback for first differing point"),
      std::string::npos);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SequentialEquivalenceStrategyDetailAlignmentAndLookupExposeErrors) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* primitives =
      NLLibrary::create(db, NLLibrary::Type::Primitives, NLName("prims"));
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* invModel = createInvModel(primitives);
  auto* top0 = createDffTop(library, "top0", invModel, false, false);
  auto* top1 = createDffTop(library, "top1", invModel, false, false);

  const auto model0 = SequentialDesignModel::extract(top0);
  const auto model1 = SequentialDesignModel::extract(top1);

  KInductionResult missingSignalResult;
  missingSignalResult.witness = KInductionResult::CounterexampleWitness{
      .badFrame = 1,
      .inputTrace = {{{0, {{"in[0]", true}}}}},
      .outputMismatches = {{"ghost[0]", false, true}},
  };
  const auto missingSignalText = detail::formatCounterexampleWitnessForTest(
      missingSignalResult, model0, model1, top0, top1);
  EXPECT_NE(
      missingSignalText.find("design0 could not resolve the differing SEC signal back into the DNL"),
      std::string::npos);
  EXPECT_NE(
      missingSignalText.find("design1 could not resolve the differing SEC signal back into the DNL"),
      std::string::npos);

  KInductionResult topInputTraceResult;
  topInputTraceResult.witness = KInductionResult::CounterexampleWitness{
      .badFrame = 1,
      .inputTrace = {{{0, {{"in[0]", true}}}}},
      .outputMismatches = {{"in[0]", false, true}},
  };
  const auto topInputTraceText = detail::formatCounterexampleWitnessForTest(
      topInputTraceResult, model0, model1, top0, top1);
  EXPECT_NE(
      topInputTraceText.find("Observed output mismatches at cycle 1:"),
      std::string::npos);

  const auto inputKey = makeSignalKey("in");
  const auto outputKey = makeSignalKey("out");
  std::unordered_map<SignalKey, std::string, SignalKeyHash> displayNames0 = {
      {inputKey, "in[0]"},
  };
  std::unordered_map<SignalKey, std::string, SignalKeyHash> displayNames1 = {
      {inputKey, "in[0]"},
  };

  EXPECT_THROW(
      detail::alignSignalsByNameForTest(
          {inputKey}, displayNames0, {outputKey}, displayNames1, "inputs"),
      std::runtime_error);
  EXPECT_THROW(
      detail::alignSignalsByNameForTest(
          {inputKey, inputKey}, displayNames0, {inputKey}, displayNames1, "inputs"),
      std::runtime_error);

  auto* universe = NLUniverse::get();
  ASSERT_NE(universe, nullptr);
  universe->setTopDesign(top0);
  auto* dnl = naja::DNL::get();
  ASSERT_NE(dnl, nullptr);

  std::optional<naja::DNL::DNLID> outTermID;
  for (naja::DNL::DNLID termID = 0; termID < dnl->getDNLTerms().size(); ++termID) {
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull() || !term.isTopPort()) {
      continue;
    }
    if (term.getSnlBitTerm()->getName().getString() == "out") {
      outTermID = termID;
      break;
    }
  }
  ASSERT_TRUE(outTermID.has_value());
  const auto outKey = detail::getTerminalPathKeyForTest(
      dnl->getDNLTerminalFromID(*outTermID));
  EXPECT_EQ(detail::findTermByKeyForTest(dnl, outKey), outTermID);

  SignalKey missingKey = outKey;
  ++missingKey.first.front();
  EXPECT_FALSE(detail::findTermByKeyForTest(dnl, missingKey).has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelHelpersCoverPhaseAndUngatedEventPaths) {
  ClockEvent defaultEvent;
  EXPECT_EQ(defaultEvent.phase, ClockPhase::Pos);
  EXPECT_EQ(defaultEvent.enable, nullptr);

  const auto domain = makeSignalKey("clk");
  ClockEvent ungated{domain, ClockPhase::Pos, nullptr};
  EXPECT_EQ(invertClockPhase(ClockPhase::Pos), ClockPhase::Neg);
  EXPECT_EQ(invertClockPhase(ClockPhase::Neg), ClockPhase::Pos);
  EXPECT_STREQ(clockPhaseName(ClockPhase::Pos), "posedge");
  EXPECT_STREQ(clockPhaseName(ClockPhase::Neg), "negedge");
  EXPECT_TRUE(clockEventIsUngated(ungated));
  EXPECT_EQ(clockEventEnableOrTrue(ungated), BoolExpr::createTrue());

  ClockEvent explicitTrue{domain, ClockPhase::Pos, BoolExpr::createTrue()};
  EXPECT_TRUE(clockEventIsUngated(explicitTrue));
  EXPECT_EQ(clockEventEnableOrTrue(explicitTrue), BoolExpr::createTrue());

  ClockEvent gated{domain, ClockPhase::Neg, BoolExpr::Var(42)};
  EXPECT_FALSE(clockEventIsUngated(gated));
  EXPECT_EQ(clockEventEnableOrTrue(gated), BoolExpr::Var(42));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelClassifiesCarrierEdgesAndGates) {
  const auto domain = makeSignalKey("clk");
  const std::unordered_map<size_t, ClockEvent> carrierEvents = {
      {10, ClockEvent{domain, ClockPhase::Pos, nullptr}},
  };

  const auto posEdge = classifyClockEventExpression(BoolExpr::Var(10), carrierEvents);
  ASSERT_TRUE(posEdge.has_value());
  EXPECT_EQ(posEdge->domain, domain);
  EXPECT_EQ(posEdge->phase, ClockPhase::Pos);
  EXPECT_EQ(posEdge->enable, nullptr);

  const auto negEdge =
      classifyClockEventExpression(BoolExpr::Not(BoolExpr::Var(10)), carrierEvents);
  ASSERT_TRUE(negEdge.has_value());
  EXPECT_EQ(negEdge->domain, domain);
  EXPECT_EQ(negEdge->phase, ClockPhase::Neg);
  EXPECT_EQ(negEdge->enable, nullptr);

  const auto andGated = classifyClockEventExpression(
      BoolExpr::And(BoolExpr::Var(10), BoolExpr::Var(20)), carrierEvents);
  ASSERT_TRUE(andGated.has_value());
  EXPECT_EQ(andGated->phase, ClockPhase::Pos);
  ASSERT_NE(andGated->enable, nullptr);
  EXPECT_FALSE(andGated->enable->evaluate({{20, false}}));
  EXPECT_TRUE(andGated->enable->evaluate({{20, true}}));

  const auto orGated = classifyClockEventExpression(
      BoolExpr::Or(BoolExpr::Var(10), BoolExpr::Var(21)), carrierEvents);
  ASSERT_TRUE(orGated.has_value());
  EXPECT_EQ(orGated->phase, ClockPhase::Pos);
  ASSERT_NE(orGated->enable, nullptr);
  EXPECT_TRUE(orGated->enable->evaluate({{21, false}}));
  EXPECT_FALSE(orGated->enable->evaluate({{21, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelRejectsAmbiguousAndMissingCarrierExpressions) {
  const auto domain = makeSignalKey("clk");
  const std::unordered_map<size_t, ClockEvent> carrierEvents = {
      {10, ClockEvent{domain, ClockPhase::Pos, nullptr}},
      {11, ClockEvent{makeSignalKey("clk2"), ClockPhase::Pos, nullptr}},
  };

  EXPECT_FALSE(classifyClockEventExpression(nullptr, carrierEvents).has_value());
  EXPECT_FALSE(classifyClockEventExpression(BoolExpr::Var(10), {}).has_value());
  EXPECT_FALSE(
      classifyClockEventExpression(
          BoolExpr::Xor(BoolExpr::Var(10), BoolExpr::Var(11)),
          carrierEvents)
          .has_value());
  EXPECT_FALSE(
      classifyClockEventExpression(
          BoolExpr::Xor(BoolExpr::Var(10), BoolExpr::Var(20)),
          carrierEvents)
          .has_value());
  EXPECT_FALSE(
      classifyClockEventExpression(BoolExpr::Var(99), carrierEvents).has_value());
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelCoversRawDagCarrierSpecializationEdges) {
  const auto domain = makeSignalKey("clk");
  const std::unordered_map<size_t, ClockEvent> carrierEvents = {
      {10, ClockEvent{domain, ClockPhase::Pos, nullptr}},
  };

  const auto makeRaw = [](KEPLER_FORMAL::Op op,
                          BoolExpr* left,
                          BoolExpr* right) {
    return KEPLER_FORMAL::BoolExprCache::getExpression({op, 0, left, right});
  };
  auto* clock = BoolExpr::Var(10);
  auto* gateA = BoolExpr::Var(20);
  auto* gateB = BoolExpr::Var(21);
  auto* gatedAnd = makeRaw(KEPLER_FORMAL::Op::AND, gateA, gateB);
  auto* gatedOr = makeRaw(KEPLER_FORMAL::Op::OR, gateA, gateB);
  auto* gatedXor = makeRaw(KEPLER_FORMAL::Op::XOR, gateA, gateB);

  for (auto* gateExpr : {gatedAnd, gatedOr, gatedXor}) {
    const auto edge =
        classifyClockEventExpression(BoolExpr::And(clock, gateExpr), carrierEvents);
    ASSERT_TRUE(edge.has_value());
    EXPECT_EQ(edge->phase, ClockPhase::Pos);
    EXPECT_EQ(edge->enable, gateExpr);
  }

  auto* rawClockAndTrue =
      makeRaw(KEPLER_FORMAL::Op::AND, clock, BoolExpr::createTrue());
  auto* shared = makeRaw(KEPLER_FORMAL::Op::AND, rawClockAndTrue, gateA);
  auto* repeated = makeRaw(KEPLER_FORMAL::Op::OR, shared, shared);
  const auto repeatedEdge =
      classifyClockEventExpression(repeated, carrierEvents);
  ASSERT_TRUE(repeatedEdge.has_value());
  EXPECT_EQ(repeatedEdge->phase, ClockPhase::Pos);
  ASSERT_NE(repeatedEdge->enable, nullptr);
  EXPECT_FALSE(repeatedEdge->enable->evaluate({{20, false}}));
  EXPECT_TRUE(repeatedEdge->enable->evaluate({{20, true}}));

  auto* invalid =
      makeRaw(KEPLER_FORMAL::Op::NONE, BoolExpr::Var(10), nullptr);
  EXPECT_THROW(classifyClockEventExpression(invalid, carrierEvents),
               std::runtime_error);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelSubstitutesVariableExpressionsAcrossSharedDag) {
  BoolExpr* shared = BoolExpr::And(BoolExpr::Var(2), BoolExpr::Var(3));
  BoolExpr* root = BoolExpr::Xor(
      BoolExpr::Or(BoolExpr::Not(shared), BoolExpr::Var(4)),
      BoolExpr::And(shared, BoolExpr::Var(5)));

  const auto unchanged = substituteBoolExprVariableExpressions(root, {});
  EXPECT_EQ(unchanged, root);
  EXPECT_EQ(substituteBoolExprVariableExpressions(nullptr, {{2, BoolExpr::Var(9)}}),
            nullptr);

  BoolExpr* replacement = BoolExpr::Or(BoolExpr::Var(8), BoolExpr::Var(9));
  BoolExpr* substituted = substituteBoolExprVariableExpressions(
      root, {{2, replacement}, {5, BoolExpr::createTrue()}});
  ASSERT_NE(substituted, nullptr);
  EXPECT_NE(substituted, root);
  EXPECT_EQ(
      substituted->evaluate({{3, true}, {4, false}, {8, false}, {9, false}}),
      root->evaluate({{2, false}, {3, true}, {4, false}, {5, true}}));
  EXPECT_EQ(
      substituted->evaluate({{3, true}, {4, true}, {8, true}, {9, false}}),
      root->evaluate({{2, true}, {3, true}, {4, true}, {5, true}}));
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelKeepsUnchangedCompositeSubstitutionNodes) {
  const std::unordered_map<size_t, BoolExpr*> replacements = {
      {2, BoolExpr::Var(9)},
  };

  auto* andExpr = BoolExpr::And(BoolExpr::Var(20), BoolExpr::Var(21));
  auto* orExpr = BoolExpr::Or(BoolExpr::Var(20), BoolExpr::Var(21));
  auto* xorExpr = BoolExpr::Xor(BoolExpr::Var(20), BoolExpr::Var(21));

  EXPECT_EQ(substituteBoolExprVariableExpressions(andExpr, replacements), andExpr);
  EXPECT_EQ(substituteBoolExprVariableExpressions(orExpr, replacements), orExpr);
  EXPECT_EQ(substituteBoolExprVariableExpressions(xorExpr, replacements), xorExpr);
}

TEST_F(SequentialEquivalenceStrategyTests,
       SecClockModelRejectsInvalidBoolExprOperators) {
  BoolExpr invalid;
  EXPECT_THROW(
      substituteBoolExprVariableExpressions(&invalid, {{2, BoolExpr::Var(9)}}),
      std::runtime_error);
}

namespace {

// The reproducer of issue 317: a program counter kept on a call stack of 32
// words. With `shadow` the design also keeps the word on top of the stack in a
// register and reads the counter from it while it is valid. With
// `staleAfterPop` that register stays valid across a pop, which is a bug.
// With `reshaped` the register is read through logic that computes the same
// value in another shape, around a register `scratch` no reset reaches: on
// the rails that read is X wherever the copy holds a 1 and `scratch` is
// unknown.
std::string shadowStackSource(const std::string& moduleName, bool shadow,
                              bool staleAfterPop, bool reshaped = false) {
  const auto onlyShadow = [shadow](const char* text) { return shadow ? text : ""; };
  return "module " + moduleName + R"( (
  input  wire       clk,
  input  wire       rst,
  input  wire       push,
  input  wire       pop,
  input  wire [3:0] target,
  output wire [3:0] pc
);
  reg [4:0] sp;
  reg [3:0] mem [0:31];
  reg       init;
)" + (shadow ? R"(  reg [3:0] buf_pc;
  reg       valid;
)" : "") + (reshaped ? R"(  reg       scratch;
  wire [3:0] copy = (buf_pc & {4{scratch}}) | (buf_pc & ~{4{scratch}});
  always @(posedge clk) if (pop) scratch <= target[0];
)" : shadow ? R"(  wire [3:0] copy = buf_pc;
)" : "") + (shadow ? R"(  assign pc = init ? 4'b0 : (valid ? copy : mem[sp]);
)" : R"(  assign pc = init ? 4'b0 : mem[sp];
)") + R"(  wire [4:0] sp_up = sp + 1'b1;
  wire [4:0] sp_dn = sp - 1'b1;
  always @(posedge clk) begin
    if (rst) begin
      sp   <= 0;
      init <= 1'b1;
)" + onlyShadow("      valid <= 1'b0;\n") + R"(    end else begin
      init <= 1'b0;
      if (push) begin
        mem[sp]    <= pc + 1'b1;
        mem[sp_up] <= target;
        sp         <= sp_up;
)" + onlyShadow("        buf_pc <= target; valid <= 1'b1;\n") + R"(      end else if (pop) begin
        sp <= sp_dn;
)" + (shadow && !staleAfterPop ? "        valid <= 1'b0;\n" : "") + R"(      end else begin
        mem[sp] <= pc + 1'b1;
)" + onlyShadow("        buf_pc <= pc + 1'b1; valid <= 1'b1;\n") + R"(      end
    end
  end
endmodule
)";
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       SignalCorrespondenceProvesRegisterCopyOfMemoryWord) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* reference = loadSystemVerilogTopFromSource(
      library, "stack_pc", shadowStackSource("stack_pc", false, false));
  auto* shadowed = loadSystemVerilogTopFromSource(
      library, "stack_pc_shadow", shadowStackSource("stack_pc_shadow", true, false));
  auto* stale = loadSystemVerilogTopFromSource(
      library, "stack_pc_stale", shadowStackSource("stack_pc_stale", true, true));

  const auto run = [&](SNLDesign* other, bool signalCorrespondence, size_t maxK) {
    SequentialEquivalenceStrategy strategy(
        reference, other, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
        SecEncoding::DualRailSteady, SecResetSpec{3, {{"rst", true}}});
    InternalRelationOptions options;
    options.signalCorrespondence = signalCorrespondence;
    strategy.setInternalRelationOptions(options);
    return strategy.run(maxK);
  };

  // The memory words and the counter outputs are equal only together, and the
  // register copy has no partner in the reference: register pairs prove
  // nothing, signal correspondence proves every output before the engine.
  const auto proved = run(shadowed, /*signalCorrespondence=*/true, 1);
  EXPECT_EQ(proved.status, SequentialEquivalenceStatus::Equivalent) << proved.reason;
  EXPECT_EQ(proved.coveredOutputs, 4u);

  const auto registersOnly = run(shadowed, /*signalCorrespondence=*/false, 1);
  EXPECT_NE(registersOnly.status, SequentialEquivalenceStatus::Equivalent)
      << registersOnly.reason;

  // A copy that goes stale is still reported, with the pass enabled.
  const auto different = run(stale, /*signalCorrespondence=*/true, 4);
  EXPECT_EQ(different.status, SequentialEquivalenceStatus::Different) << different.reason;
}

TEST_F(SequentialEquivalenceStrategyTests,
       SignalCorrespondenceOnBinaryFunctionsProvesReshapedRegisterCopy) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* reference = loadSystemVerilogTopFromSource(
      library, "stack_pc", shadowStackSource("stack_pc", false, false));
  auto* reshaped = loadSystemVerilogTopFromSource(
      library, "stack_pc_reshaped",
      shadowStackSource("stack_pc_reshaped", true, false, /*reshaped=*/true));
  auto* stale = loadSystemVerilogTopFromSource(
      library, "stack_pc_reshaped_stale",
      shadowStackSource("stack_pc_reshaped_stale", true, true, /*reshaped=*/true));

  const auto run = [&](SNLDesign* other, bool binaryRelationRound, size_t maxK,
                       SecEngine engine = SecEngine::Pdr) {
    SequentialEquivalenceStrategy strategy(
        reference, other, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
        SecEncoding::DualRailSteady, SecResetSpec{3, {{"rst", true}}});
    InternalRelationOptions options;
    options.binaryRelationRound = binaryRelationRound;
    strategy.setInternalRelationOptions(options);
    return strategy.run(maxK);
  };

  // The counter of the reshaped design is X on the rails where the
  // reference holds a value, so no class of rail values relates the two and
  // the words written from it differ the same way. The binary functions are
  // equal, and signal correspondence on them proves every output before the
  // engine.
  const auto proved = run(reshaped, /*binaryRelationRound=*/true, 1);
  EXPECT_EQ(proved.status, SequentialEquivalenceStatus::Equivalent) << proved.reason;
  EXPECT_EQ(proved.coveredOutputs, 4u);

  const auto railsOnly = run(reshaped, /*binaryRelationRound=*/false, 1);
  EXPECT_NE(railsOnly.status, SequentialEquivalenceStatus::Equivalent) << railsOnly.reason;

  // IMC runs the same passes.
  const auto provedByImc =
      run(reshaped, /*binaryRelationRound=*/true, 1, SecEngine::Imc);
  EXPECT_EQ(provedByImc.status, SequentialEquivalenceStatus::Equivalent)
      << provedByImc.reason;
  EXPECT_EQ(provedByImc.coveredOutputs, 4u);
  const auto railsOnlyImc =
      run(reshaped, /*binaryRelationRound=*/false, 1, SecEngine::Imc);
  EXPECT_NE(railsOnlyImc.status, SequentialEquivalenceStatus::Equivalent)
      << railsOnlyImc.reason;

  // A copy that goes stale is still reported.
  const auto different = run(stale, /*binaryRelationRound=*/true, 4);
  EXPECT_EQ(different.status, SequentialEquivalenceStatus::Different) << different.reason;
}

namespace {

// `a` is cleared by the reset. `b` follows `a` one cycle later, or keeps a
// value of its own that no reset reaches.
std::string resetReachSource(const std::string& name, bool followsReset) {
  return "module " + name + R"((input logic clk, input logic rst, input logic d,
    output logic q, output logic r);
  logic a;
  logic b;
  always_ff @(posedge clk) begin
    if (rst) a <= 1'b0;
    else a <= d;
)" + (followsReset ? "    b <= a;\n" : "    b <= b ^ d;\n") + R"(  end
  assign q = a;
  assign r = b;
endmodule
)";
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       ResetReportCountsTheStateTheResetLeavesUnknown) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* kept0 = loadSystemVerilogTopFromSource(
      library, "kept0", resetReachSource("kept0", /*followsReset=*/false));
  auto* kept1 = loadSystemVerilogTopFromSource(
      library, "kept1", resetReachSource("kept1", /*followsReset=*/false));
  auto* chain0 = loadSystemVerilogTopFromSource(
      library, "chain0", resetReachSource("chain0", /*followsReset=*/true));
  auto* chain1 = loadSystemVerilogTopFromSource(
      library, "chain1", resetReachSource("chain1", /*followsReset=*/true));

  const auto run = [&](SNLDesign* design0, SNLDesign* design1, SecEncoding encoding,
                       SecResetSpec reset, bool binaryRelationRound = true,
                       SecEngine engine = SecEngine::Pdr) {
    SequentialEquivalenceStrategy strategy(
        design0, design1, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
        encoding, std::move(reset));
    InternalRelationOptions options;
    options.binaryRelationRound = binaryRelationRound;
    strategy.setInternalRelationOptions(options);
    return strategy.run(2).resetReport;
  };
  const SecResetSpec oneCycle{1, {{"rst", true}}};
  const SecResetSpec twoCycles{2, {{"rst", true}}};

  // No reset reaches `b`: it is X after any window, in both designs.
  const auto kept = run(kept0, kept1, SecEncoding::DualRailSteady, twoCycles);
  EXPECT_TRUE(kept.leavesUnknownState());
  EXPECT_EQ(kept.resetCycles, 2u);
  EXPECT_TRUE(kept.binaryPasses);
  EXPECT_TRUE(kept.stateSignalPass);
  for (const auto& unknown : kept.unknownState) {
    EXPECT_EQ(unknown.unknownBits, 1u);
    EXPECT_EQ(unknown.stateBits, 2u);
    ASSERT_EQ(unknown.examples.size(), 1u);
    EXPECT_FALSE(unknown.examples.front().empty());
  }

  // The switch of the binary passes is reported, for every engine.
  EXPECT_FALSE(run(kept0, kept1, SecEncoding::DualRailSteady, twoCycles,
                   /*binaryRelationRound=*/false).binaryPasses);
  EXPECT_TRUE(run(kept0, kept1, SecEncoding::DualRailSteady, twoCycles,
                  /*binaryRelationRound=*/true, SecEngine::Imc).binaryPasses);

  // `b` takes the reset value of `a` one cycle later: one cycle leaves it X,
  // two cycles reach it.
  const auto shortWindow = run(chain0, chain1, SecEncoding::DualRailSteady, oneCycle);
  EXPECT_EQ(shortWindow.unknownState[0].unknownBits, 1u);
  EXPECT_EQ(shortWindow.unknownState[1].unknownBits, 1u);
  const auto fullWindow = run(chain0, chain1, SecEncoding::DualRailSteady, twoCycles);
  EXPECT_FALSE(fullWindow.leavesUnknownState());
  EXPECT_EQ(fullWindow.unknownState[0].stateBits, 2u);

  // Without a reset window every register without a boot value is X.
  const auto noReset = run(chain0, chain1, SecEncoding::DualRailSteady, {});
  EXPECT_EQ(noReset.resetCycles, 0u);
  EXPECT_EQ(noReset.unknownState[0].unknownBits, 2u);
  EXPECT_EQ(noReset.unknownState[1].unknownBits, 2u);

  // The binary encoding has no X: the outputs reading such state are
  // compared on three-valued values, and the report is the one of that part.
  // The binary passes are off there.
  const auto binary = run(kept0, kept1, SecEncoding::Binary, twoCycles);
  EXPECT_TRUE(binary.leavesUnknownState());
  EXPECT_FALSE(binary.binaryPasses);
  EXPECT_TRUE(binary.stateSignalPass);
}

namespace {

// `r` is set to 1 by the reset and is 0 from the next cycle on. The redundant
// design computes that 0 from `m`, which no reset reaches: the value does not
// depend on `m`, but the rails of `r` show X. Its output `o` is the constant
// 1. The plain design writes the 0 directly and drives `o` from `r`. The two
// agree on the first cycle after the reset and differ on `o` from the second.
std::string unknownReadSource(const std::string& name, bool redundant) {
  return "module " + name + R"((input logic clk, input logic rst, input logic d,
    output logic o, output logic p);
  logic m;
  logic r;
  logic x;
  assign x = (m & d) | (m & ~d);
  always_ff @(posedge clk) begin
    m <= m ^ d;
    if (rst) r <= 1'b1;
)" + (redundant ? "    else r <= x ^ m;\n" : "    else r <= 1'b0;\n") + R"(  end
)" + (redundant ? "  assign o = 1'b1;\n" : "  assign o = r;\n") + R"(  assign p = r;
endmodule
)";
}

SequentialEquivalenceResult runUnknownReadPair(bool binaryRelationRound) {
  NLUniverse::create();
  auto* db = NLDB::create(NLUniverse::get());
  auto* library =
      NLLibrary::create(db, NLLibrary::Type::Standard, NLName("designs"));
  auto* redundant = loadSystemVerilogTopFromSource(
      library, "unknown_read_redundant",
      unknownReadSource("unknown_read_redundant", /*redundant=*/true));
  auto* plain = loadSystemVerilogTopFromSource(
      library, "unknown_read_plain",
      unknownReadSource("unknown_read_plain", /*redundant=*/false));
  SequentialEquivalenceStrategy strategy(
      redundant, plain, KEPLER_FORMAL::Config::SolverType::KISSAT, SecEngine::Pdr,
      SecEncoding::DualRailSteady, SecResetSpec{2, {{"rst", true}}});
  InternalRelationOptions options;
  options.binaryRelationRound = binaryRelationRound;
  strategy.setInternalRelationOptions(options);
  return strategy.run(40);
}

}  // namespace

TEST_F(SequentialEquivalenceStrategyTests,
       RedundantUnknownReadDiffersWithoutTheBinaryPasses) {
  // On the rails alone the plain `r` is a known 0 against the constant 1.
  const auto result = runUnknownReadPair(/*binaryRelationRound=*/false);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different) << result.reason;
}

// The binary round proves the two `r` equal, which they are. Merging them
// would put the X of the redundant `r` on the plain one, `o` would compare 1
// against X and the difference would be lost; the pair is constrained on the
// rails and never merged.
TEST_F(SequentialEquivalenceStrategyTests,
       BinaryRoundKeepsADifferenceVisible) {
  const auto result = runUnknownReadPair(/*binaryRelationRound=*/true);
  EXPECT_EQ(result.status, SequentialEquivalenceStatus::Different) << result.reason;
}

// Issue #312: guarded equality is false/true regardless of design order.
// Decode each design's output rails and retain them through nonzero slices.
TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCounterexampleValuesFollowDesignOrder) {
  for (const auto engine :
       {SecEngine::KInduction, SecEngine::Pdr, SecEngine::Imc}) {
    auto models = makeWideFrameZeroMismatchModelsForTest(3, 0);
    const auto probe = makeSignalKey("wideFrameZeroProbe");
    models.model0.observedOutputExprByKey[probe] = BoolExpr::createFalse();
    models.model1.observedOutputExprByKey[probe] = BoolExpr::createTrue();
    for (bool swap : {false, true}) {
      SequentialEquivalenceStrategy strategy(
          nullptr, nullptr, KEPLER_FORMAL::Config::SolverType::KISSAT, engine,
          SecEncoding::DualRailSteady);
      const auto result =
          swap ? strategy.runExtractedModels(models.model1, models.model0, 2)
               : strategy.runExtractedModels(models.model0, models.model1, 2);
      ASSERT_EQ(result.status, SequentialEquivalenceStatus::Different);
      ASSERT_TRUE(result.witness);
      ASSERT_EQ(result.witness->outputMismatches.size(), 1u);
      const auto& mismatch = result.witness->outputMismatches.front();
      EXPECT_NE(mismatch.design0Value, mismatch.design1Value);
      EXPECT_EQ(mismatch.design0Value, swap);
      EXPECT_EQ(mismatch.design1Value, !swap);
    }
  }
}

TEST_F(SequentialEquivalenceStrategyTests,
       DualRailCounterexampleValuesSurviveOutputBatching) {
  KInductionProblem source;
  source.usesDualRailStateEncoding = true;
  source.observedOutputNames = {"same[0]", "left[0]", "right[0]"};
  source.observedOutputExprs0 = {
      BoolExpr::createTrue(), BoolExpr::createFalse(), BoolExpr::createFalse()};
  source.observedOutputExprs1 = {BoolExpr::createTrue(), BoolExpr::createTrue(),
                                 BoolExpr::createTrue()};
  source.dualRailObservedOutputs0 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::createTrue(), BoolExpr::createFalse()},
      {BoolExpr::createFalse(), BoolExpr::createTrue()}};
  source.dualRailObservedOutputs1 = {
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::createFalse(), BoolExpr::createTrue()},
      {BoolExpr::createTrue(), BoolExpr::createFalse()}};
  KInductionProblem batch = source;
  for (size_t output : {1u, 2u}) {
    configureOutputBatchProblem(batch, source, output, output + 1);
    const auto witness = findBaseCounterexample(
        batch, KEPLER_FORMAL::Config::SolverType::KISSAT, 0);
    ASSERT_TRUE(witness);
    ASSERT_EQ(witness->outputMismatches.size(), 1u);
    EXPECT_EQ(witness->outputMismatches[0].signal,
              source.observedOutputNames[output]);
    EXPECT_EQ(witness->outputMismatches[0].design0Value, output == 1);
    EXPECT_EQ(witness->outputMismatches[0].design1Value, output == 2);
  }
}
