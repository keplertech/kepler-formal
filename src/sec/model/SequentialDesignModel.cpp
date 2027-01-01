// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "model/SequentialDesignModel.h"

#include "DnlLifetime.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <unordered_map>
#include <vector>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

#include "DNL.h"
#include "NLDB0.h"
#include "NLName.h"
#include "NLUniverse.h"
#include "SNLBusTerm.h"
#include "SNLBusTermBit.h"
#include "SNLDesignModeling.h"
#include "SNLBusNet.h"
#include "SNLBusNetBit.h"
#include "SNLInstParameter.h"
#include "SNLInstTerm.h"
#include "SNLInstance.h"
#include "SNLPath.h"
#include "../../clauses/SNLLogicCloud.h"
#include "../../config/Config.h"
#include "../../clauses/Tree2BoolExpr.h"
#include "common/BoolExprUtils.h"
#include "model/ClockLevels.h"
#include "model/SecNetlistChecks.h"
#include "model/StatefulCellDecomposition.h"
#include "../../strategies/miter/BuildPrimaryOutputClauses.h"

namespace KEPLER_FORMAL::SEC {

namespace {

struct PendingPinTerm {
  naja::DNL::DNLID termID = naja::DNL::DNLID_MAX;
  naja::NL::NLID::Bit bit = 0;
};

using PendingTermMap =
    std::unordered_map<const naja::NL::SNLBitTerm*, PendingPinTerm>;

struct StateOutputTerm {
  naja::DNL::DNLID termID = naja::DNL::DNLID_MAX;
  naja::NL::NLID::Bit bit = 0;
  size_t stateIndex = 0;
  bool complemented = false;
};

struct OpaqueStateOutputTerm {
  naja::DNL::DNLID termID = naja::DNL::DNLID_MAX;
  std::string reason;
};

struct PendingStateReference {
  naja::DNL::DNLID termID = naja::DNL::DNLID_MAX;
  bool complemented = false;
};

struct PendingTransition {  // LCOV_EXCL_LINE
  SignalKey stateKey;
  naja::DNL::DNLID stateTermID = naja::DNL::DNLID_MAX;
  bool stateOutputIsComplemented = false;
  size_t modelStateIndex = 0;
  std::vector<SignalKey> complementedStateKeys;
  PendingTermMap modelTermIDs;
  std::vector<PendingStateReference> stateReferences;
  const naja::NL::SNLDesignModeling::SequentialState* sequentialState = nullptr;
  const naja::NL::SNLDesignModeling::BooleanExpression* clockedOn = nullptr;
  std::vector<PendingPinTerm> clockTermIDs;
  // Latch: `clockedOn` is the level-sensitive enable, `nextState` the data.
  bool isLatch = false;
  naja::NL::NLDB0::UpdateRegion region =
      naja::NL::NLDB0::UpdateRegion::Design;
};

struct PendingMemoryReadPort {
  std::vector<naja::DNL::DNLID> addressTermIDs;
  std::vector<naja::DNL::DNLID> dataTermIDs;
  // A clocked read port of a DB0 memory: its data is a register on this clock,
  // with this enable and this reset. One digit per data bit, bit 0 first, for
  // the value the reset gives and for the value at the start, `x` when the
  // start is not given.
  std::optional<naja::DNL::DNLID> clockTermID;
  std::vector<naja::DNL::DNLID> enableTermIDs;
  bool enableActiveLow = false;
  std::optional<naja::DNL::DNLID> resetTermID;
  naja::NL::SNLDesignModeling::MemoryResetMode resetMode =
      naja::NL::SNLDesignModeling::MemoryResetMode::None;
  naja::NL::SNLDesignModeling::MemoryReadPort::Mode mode =
      naja::NL::SNLDesignModeling::MemoryReadPort::Mode::ReadFirst;
  std::string resetValues;
  std::string initialValues;
};

struct PendingMemoryWritePort {
  std::vector<naja::DNL::DNLID> addressTermIDs;
  std::vector<naja::DNL::DNLID> dataTermIDs;
  std::vector<naja::DNL::DNLID> maskTermIDs;
  std::vector<naja::DNL::DNLID> enableTermIDs;
  std::vector<std::vector<naja::DNL::DNLID>> extraWriteInputTermIDs;
  std::optional<naja::DNL::DNLID> clockTermID;
};

struct PendingMemoryCellState {
  SignalKey key;
  std::string displayName;
  size_t cellIndex = 0;
  size_t bitIndex = 0;
};

struct PendingMemoryReadOutput {
  SignalKey key;
  size_t portIndex = 0;
  size_t bitIndex = 0;
};

// A read data bit of a clocked read port: the value it takes at an edge of
// the port clock, and its asynchronous reset with the value that gives.
struct PendingMemoryReadRegister {
  SignalKey key;
  size_t portIndex = 0;
  BoolExpr* atEdge = nullptr;
  BoolExpr* asyncReset = nullptr;
  BoolExpr* resetValue = nullptr;
};

struct PendingMemoryInstance {
  size_t width = 0;
  size_t depth = 0;
  size_t abits = 0;
  naja::NL::SNLDesignModeling::MemoryResetMode resetMode =
      naja::NL::SNLDesignModeling::MemoryResetMode::None;
  std::optional<naja::DNL::DNLID> resetTermID;
  // With a reset the word that it loads, one digit per bit, word 0 first.
  std::string resetDigits;
  // Whether the write ports stand for always blocks of their own.
  bool separateWritePorts = false;
  std::vector<PendingMemoryReadPort> readPorts;
  std::vector<PendingMemoryWritePort> writePorts;
  std::vector<PendingMemoryCellState> cellStates;
  std::vector<PendingMemoryReadOutput> readOutputs;
  // A DB0 memory reads asynchronously, its clocked read ports aside: see
  // readRegisters. A memory macro's read output is clocked.
  bool asynchronousRead = false;
  // A read port of a memory macro with a clock, an enable or a reset, which
  // the model does not show: such a memory is in no clock domain.
  bool registeredRead = false;
  // The read data bits of the clocked read ports of a DB0 memory.
  std::vector<PendingMemoryReadRegister> readRegisters;
  // The clock pin the write ports share, when a gate on that clock is modeled:
  // see gateStructuredMemoryWritesByClock.
  std::optional<naja::DNL::DNLID> writeClockTermID;
  // Per cell state, its update before that gate.
  std::vector<BoolExpr*> ungatedCellNextExprs;
  // The address, data, enable and mask pins of the write ports as built, and
  // the condition of an asynchronous reset.
  std::vector<BoolExpr*> writePinExprs;
  BoolExpr* asyncResetExpr = nullptr;
  // The clock pin of every write port, and whether a write port has none:
  // the clocks the cells are written on.
  std::vector<naja::DNL::DNLID> writeClockTermIDs;
  bool writeClockMissing = false;
  // Per cell state, its writes in the order of the ports, when they have
  // different clock pins.
  std::vector<std::vector<ClockedWrite>> cellWrites;
};

struct SequentialInstanceScan {
  PendingTermMap modelTermIDs;
  std::vector<StateOutputTerm> stateOutputs;
  std::vector<OpaqueStateOutputTerm> opaqueStateOutputs;
  std::vector<std::optional<std::string>> opaqueStateReasons;
  const naja::NL::SNLDesignModeling::SequentialModel* model = nullptr;
  bool isLatch = false;
  naja::NL::NLDB0::UpdateRegion region =
      naja::NL::NLDB0::UpdateRegion::Design;
};

struct BuiltObservedExpr {  // LCOV_EXCL_LINE
  BoolExpr* expr = nullptr;  // LCOV_EXCL_LINE
  std::optional<ConnectivitySkipInfo> connectivitySkip;
  std::string unsupportedReason;
};

using BuilderSkippedOutputInfo = KEPLER_FORMAL::BuildPrimaryOutputClauses::SkippedOutputInfo;
using BuilderSkippedOutputReason =
    KEPLER_FORMAL::BuildPrimaryOutputClauses::SkippedOutputReason;

std::string normalizePinName(const std::string& name);

ConnectivitySkipInfo makeOpaqueInternalSkip(std::string detail);
ConnectivitySkipInfo makeOpaqueInternalSkip(
    const naja::DNL::DNLTerminalFull& terminal,
    std::string reason);

bool isClockTreeBufferCell(const naja::DNL::DNLTerminalFull& term);

bool isPotentialClockTreeBufferCell(const naja::DNL::DNLTerminalFull& term);

std::optional<naja::DNL::DNLID> getClockTreeBufferSourceDriverTerm(
    naja::DNL::DNLFull* dnl,
    const naja::DNL::DNLTerminalFull& outputTerm);

bool hasBuildableCombinationalRoot(
    naja::DNL::DNLFull* dnl,
    naja::DNL::DNLID requestedTermID,
    const LeafBoundary* boundary) {
  if (dnl == nullptr || requestedTermID == naja::DNL::DNLID_MAX) {
    // LCOV_EXCL_START
    return false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  std::unordered_set<naja::DNL::DNLID> visitedTerms;
  naja::DNL::DNLID currentTermID = requestedTermID;
  while (currentTermID != naja::DNL::DNLID_MAX &&
         visitedTerms.insert(currentTermID).second) {
    const auto& currentTerm = dnl->getDNLTerminalFromID(currentTermID);
    if (boundary && boundary->isInput(currentTermID)) {
      return true;
    }
    if (currentTerm.isNull()) {
      // LCOV_EXCL_START
      return false;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (currentTerm.isTopPort() &&
        currentTerm.getSnlBitTerm()->getDirection() !=
            naja::NL::SNLBitTerm::Direction::Output) {
      return true;
    }

    if (currentTerm.getSnlBitTerm()->getDirection() !=
        naja::NL::SNLBitTerm::Direction::Output) {
      const auto isoID = currentTerm.getIsoID();
      if (isoID == naja::DNL::DNLID_MAX) {
        // LCOV_EXCL_START
        return false;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      if (iso.isConstant()) {
        // LCOV_EXCL_START
        return true;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      if (iso.getDrivers().size() != 1) {
        // LCOV_EXCL_START
        return false;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      currentTermID = iso.getDrivers().front();
      continue;
    }

    if (currentTerm.isTopPort()) {
      // LCOV_EXCL_START
      return false;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (isClockTreeBufferCell(currentTerm)) {
      // LCOV_EXCL_START
      if (const auto sourceDriver =  // LCOV_EXCL_LINE
              getClockTreeBufferSourceDriverTerm(dnl, currentTerm)) {  // LCOV_EXCL_LINE
        currentTermID = *sourceDriver;  // LCOV_EXCL_LINE
        continue;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      return false;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }

    const auto& instance = currentTerm.getDNLInstance();
    auto* model = instance.getSNLModel();
    if (model == nullptr) {
      // LCOV_EXCL_START
      return false;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (NLDB0::isAssign(model)) {
      std::optional<naja::DNL::DNLID> passthroughDriver;
      for (auto* inputBitTerm : naja::NL::SNLDesignModeling::getCombinatorialInputs(
               const_cast<naja::NL::SNLBitTerm*>(currentTerm.getSnlBitTerm()))) {
        if (inputBitTerm == nullptr ||
            inputBitTerm->getDirection() ==
                naja::NL::SNLBitTerm::Direction::Output) {
          // LCOV_EXCL_START
          continue;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }
        const auto& inputTerm = instance.getTerminalFromBitTerm(inputBitTerm);
        if (inputTerm.isNull() || inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
          // LCOV_EXCL_START
          passthroughDriver.reset();  // LCOV_EXCL_LINE
          break;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }
        const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
        if (iso.isConstant() || iso.getDrivers().size() != 1) {
          passthroughDriver.reset();
          break;
        }
        // LCOV_EXCL_START
        if (passthroughDriver.has_value()) {  // LCOV_EXCL_LINE
          passthroughDriver.reset();  // LCOV_EXCL_LINE
          break;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        passthroughDriver = iso.getDrivers().front();  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      if (passthroughDriver.has_value()) {
        // LCOV_EXCL_START
        currentTermID = *passthroughDriver;  // LCOV_EXCL_LINE
        continue;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      return false;
    }

    const auto* bitTerm = currentTerm.getSnlBitTerm();
    if (naja::NL::SNLDesignModeling::getTruthTableCount(model) == 0) {
      return false;
    }
    const auto& truthTable = naja::NL::SNLDesignModeling::getTruthTable(
        instance.getSNLInstance(), bitTerm->getOrderID());
    return truthTable.isInitialized();
  }

  // LCOV_EXCL_START
  return false;  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
}

const char* describeBuilderSkippedOutputReason(
    BuilderSkippedOutputReason reason) {
  switch (reason) {
    case BuilderSkippedOutputReason::NoDriver:
      return "no_driver";
    case BuilderSkippedOutputReason::UnknownConstant:
      return "unknown_constant";
    case BuilderSkippedOutputReason::MultiDriver:
      // LCOV_EXCL_START
      return "multi_driver";  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    case BuilderSkippedOutputReason::LogicalLoop:
      // LCOV_EXCL_START
      return "logical_loop";  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    case BuilderSkippedOutputReason::OpaqueInternal:
      return "opaque_internal";
    case BuilderSkippedOutputReason::None:
      // LCOV_EXCL_START
      return "none";  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  return "unknown";  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
}

std::optional<ConnectivitySkipInfo> getConnectivitySkipInfo(
    const BuilderSkippedOutputInfo& info) {
  switch (info.reason) {
    case BuilderSkippedOutputReason::NoDriver:
      return ConnectivitySkipInfo{ConnectivitySkipOrigin::NoDriver, info.detail};
    case BuilderSkippedOutputReason::UnknownConstant:
      return ConnectivitySkipInfo{ConnectivitySkipOrigin::UnknownConstant, info.detail};
    case BuilderSkippedOutputReason::MultiDriver:
      return ConnectivitySkipInfo{ConnectivitySkipOrigin::MultiDriver, info.detail};
    case BuilderSkippedOutputReason::LogicalLoop:
      return ConnectivitySkipInfo{
          ConnectivitySkipOrigin::LogicalLoop, info.detail};
    case BuilderSkippedOutputReason::OpaqueInternal:
      return ConnectivitySkipInfo{
          ConnectivitySkipOrigin::OpaqueInternal, info.detail};
    // LCOV_EXCL_START
    case BuilderSkippedOutputReason::None:  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
    default:
      // LCOV_EXCL_START
      return std::nullopt;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
  }
}

// LCOV_EXCL_START
BuiltObservedExpr buildObservedExprForTerm(  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP
    naja::DNL::DNLID termID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::vector<naja::DNL::DNLID>& inputTerms,
    const std::vector<naja::DNL::DNLID>& outputTerms,
    const std::vector<size_t>& termDNLID2varID) {
  // LCOV_EXCL_START
  BuiltObservedExpr result;  // LCOV_EXCL_LINE
  if (const auto exprIt = outputExprByTerm.find(termID);  // LCOV_EXCL_LINE
      exprIt != outputExprByTerm.end()) {  // LCOV_EXCL_LINE
    result.expr = exprIt->second;  // LCOV_EXCL_LINE
    return result;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // LCOV_EXCL_START
  auto* dnl = naja::DNL::get();  // LCOV_EXCL_LINE
  if (dnl == nullptr) {  // LCOV_EXCL_LINE
    result.unsupportedReason = "DNL is not available while rebuilding a SEC boundary";  // LCOV_EXCL_LINE
    return result;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // LCOV_EXCL_START
  std::vector<bool> isPIs(dnl->getNBterms(), false);  // LCOV_EXCL_LINE
  for (const auto inputTermID : inputTerms) {  // LCOV_EXCL_LINE
    if (inputTermID < isPIs.size()) {  // LCOV_EXCL_LINE
      isPIs[inputTermID] = true;  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // LCOV_EXCL_START
  std::vector<bool> isPOs(dnl->getNBterms(), false);  // LCOV_EXCL_LINE
  for (const auto outputTermID : outputTerms) {  // LCOV_EXCL_LINE
    if (outputTermID < isPOs.size()) {  // LCOV_EXCL_LINE
      isPOs[outputTermID] = true;  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  auto describeTerm = [&](const naja::DNL::DNLTerminalFull& term) {  // LCOV_EXCL_LINE
    return term.getSnlBitTerm()->getDesign()->getName().getString() + "." +  // LCOV_EXCL_LINE
           term.getSnlBitTerm()->getName().getString() + "[" +  // LCOV_EXCL_LINE
           std::to_string(term.getSnlBitTerm()->getBit()) + "]";  // LCOV_EXCL_LINE
  };  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  auto buildFromOutputTerm = [&](naja::DNL::DNLID outputTermID) {  // LCOV_EXCL_LINE
    BuiltObservedExpr localResult;  // LCOV_EXCL_LINE
    auto localIsPOs = isPOs;  // LCOV_EXCL_LINE
    if (outputTermID < localIsPOs.size()) {  // LCOV_EXCL_LINE
      localIsPOs[outputTermID] = true;  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    KEPLER_FORMAL::SNLLogicCloud cloud(  // LCOV_EXCL_LINE
        outputTermID,  // LCOV_EXCL_LINE
        isPIs,  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
        localIsPOs,
        true);
    // LCOV_EXCL_START
    cloud.compute();  // LCOV_EXCL_LINE
    if (cloud.getTruthTable().isValid()) {  // LCOV_EXCL_LINE
      for (const auto inputTermID : cloud.getInputs()) {  // LCOV_EXCL_LINE
        if (inputTermID == naja::DNL::DNLID_MAX) {  // LCOV_EXCL_LINE
          continue;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }  // LCOV_EXCL_LINE
        // LCOV_EXCL_START
        if (inputTermID >= termDNLID2varID.size() ||  // LCOV_EXCL_LINE
            termDNLID2varID[inputTermID] < 2) {  // LCOV_EXCL_LINE
          localResult.connectivitySkip = getConnectivitySkipInfo(
              BuildPrimaryOutputClauses::describeUnmappedTerm(
                  inputTermID, "encountered internal frontier term " +
                      std::to_string(inputTermID) +
                      " that was not collected as a primary input"));
          // LCOV_EXCL_STOP
          // LCOV_EXCL_START
          cloud.destroy();  // LCOV_EXCL_LINE
          return localResult;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }  // LCOV_EXCL_LINE
      }  // LCOV_EXCL_LINE
      // LCOV_EXCL_START
      cloud.getTruthTable().finalize();  // LCOV_EXCL_LINE
      localResult.expr =  // LCOV_EXCL_LINE
          KEPLER_FORMAL::Tree2BoolExpr::convert(cloud.getTruthTable(), termDNLID2varID);  // LCOV_EXCL_LINE
      cloud.destroy();  // LCOV_EXCL_LINE
      return localResult;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }

    // LCOV_EXCL_START
    switch (cloud.getSkipReason()) {  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
      case KEPLER_FORMAL::SNLLogicCloud::SkipReason::NoDriver:
        // LCOV_EXCL_START
        localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
            ConnectivitySkipOrigin::NoDriver, cloud.getSkipReasonText()};  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      case KEPLER_FORMAL::SNLLogicCloud::SkipReason::MultiDriver:
        // LCOV_EXCL_START
        localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
            ConnectivitySkipOrigin::MultiDriver, cloud.getSkipReasonText()};  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      case KEPLER_FORMAL::SNLLogicCloud::SkipReason::LogicalLoop:
        // LCOV_EXCL_START
        localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
            ConnectivitySkipOrigin::LogicalLoop, cloud.getSkipReasonText()};  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
      case KEPLER_FORMAL::SNLLogicCloud::SkipReason::OpaqueInternal:
        localResult.connectivitySkip = makeOpaqueInternalSkip(
            cloud.getSkipReasonText());
        break;
      case KEPLER_FORMAL::SNLLogicCloud::SkipReason::None:  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
      default:
        // LCOV_EXCL_START
        localResult.unsupportedReason = "failed to build a Boolean expression";  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
    }
    // LCOV_EXCL_START
    cloud.destroy();  // LCOV_EXCL_LINE
    return localResult;  // LCOV_EXCL_LINE
  };  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  std::unordered_set<naja::DNL::DNLID> visitedTerms;  // LCOV_EXCL_LINE
  auto buildRecursively = [&](auto&& self,  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
                              naja::DNL::DNLID currentTermID) -> BuiltObservedExpr {
    // LCOV_EXCL_START
    BuiltObservedExpr localResult;  // LCOV_EXCL_LINE
    if (!visitedTerms.insert(currentTermID).second) {  // LCOV_EXCL_LINE
      localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
          ConnectivitySkipOrigin::LogicalLoop,
          // LCOV_EXCL_START
          "a logical loop was detected while rebuilding a SEC boundary"};  // LCOV_EXCL_LINE
      return localResult;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }

    // LCOV_EXCL_START
    if (const auto exprIt = outputExprByTerm.find(currentTermID);  // LCOV_EXCL_LINE
        exprIt != outputExprByTerm.end()) {  // LCOV_EXCL_LINE
      localResult.expr = exprIt->second;  // LCOV_EXCL_LINE
      return localResult;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }

    // LCOV_EXCL_START
    if (currentTermID < termDNLID2varID.size() && isPIs[currentTermID]) {  // LCOV_EXCL_LINE
      const size_t varID = termDNLID2varID[currentTermID];  // LCOV_EXCL_LINE
      if (varID == 0) {  // LCOV_EXCL_LINE
        localResult.expr = BoolExpr::createFalse();  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (varID == 1) {  // LCOV_EXCL_LINE
        localResult.expr = BoolExpr::createTrue();  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (varID >= 2) {  // LCOV_EXCL_LINE
        localResult.expr = BoolExpr::Var(varID);  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
    // LCOV_EXCL_START
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP

    // LCOV_EXCL_START
    const auto& term = dnl->getDNLTerminalFromID(currentTermID);  // LCOV_EXCL_LINE
    if (term.getSnlBitTerm()->getDirection() !=  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
        naja::NL::SNLBitTerm::Direction::Output) {
      // LCOV_EXCL_START
      if (term.getIsoID() == naja::DNL::DNLID_MAX) {  // LCOV_EXCL_LINE
        localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
            ConnectivitySkipOrigin::NoDriver,
            // LCOV_EXCL_START
            "term `" + describeTerm(term) + "` is not connected"};  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }

      // LCOV_EXCL_START
      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID());  // LCOV_EXCL_LINE
      if (iso.isConstant0()) {  // LCOV_EXCL_LINE
        localResult.expr = BoolExpr::createFalse();  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (iso.isConstant1()) {  // LCOV_EXCL_LINE
        localResult.expr = BoolExpr::createTrue();  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (iso.getDrivers().empty()) {  // LCOV_EXCL_LINE
        localResult.connectivitySkip = getConnectivitySkipInfo(
            BuildPrimaryOutputClauses::describeUnmappedTerm(
                currentTermID, "term `" + describeTerm(term) + "` has no drivers"));
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      if (iso.getDrivers().size() > 1) {  // LCOV_EXCL_LINE
        localResult.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
            ConnectivitySkipOrigin::MultiDriver,
            // LCOV_EXCL_START
            "term `" + describeTerm(term) + "` has multiple drivers"};  // LCOV_EXCL_LINE
        return localResult;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      // LCOV_EXCL_START
      return self(self, iso.getDrivers().front());  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }

    // LCOV_EXCL_START
    return buildFromOutputTerm(currentTermID);  // LCOV_EXCL_LINE
  };  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP

  // LCOV_EXCL_START
  return buildRecursively(buildRecursively, termID);  // LCOV_EXCL_LINE
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

struct MaterializedBuilderOutputs {
  std::vector<naja::DNL::DNLID> inputs;
  std::vector<naja::DNL::DNLID> outputs;
  std::vector<std::pair<naja::DNL::DNLID, size_t>> unknownReadVars;
  std::vector<size_t> termDNLID2varID;
  std::unordered_map<naja::DNL::DNLID, BoolExpr*> outputExprByTerm;
  std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo> skippedOutputsByTerm;
};

void appendUniqueTermIDs(
    std::vector<naja::DNL::DNLID>& dest,
    const std::vector<naja::DNL::DNLID>& src) {
  std::unordered_set<naja::DNL::DNLID> seen(dest.begin(), dest.end());
  for (const auto termID : src) {
    if (seen.insert(termID).second) {
      dest.push_back(termID);
    }
  }
}

bool isUnassignedBuilderVarID(size_t varID) {
  return varID == static_cast<size_t>(-1);
}

void mergeBuilderTermVarIDs(
    std::vector<size_t>& dest,
    const std::vector<size_t>& src) {
  if (src.size() > dest.size()) {
    // LCOV_EXCL_START
    dest.resize(src.size(), static_cast<size_t>(-1));  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
  for (size_t index = 0; index < src.size(); ++index) {
    if (isUnassignedBuilderVarID(dest[index]) &&
        !isUnassignedBuilderVarID(src[index])) {
      // LCOV_EXCL_START
      dest[index] = src[index];  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
}

// LCOV_EXCL_START
void mergeMaterializedBuilderOutputs(  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP
    MaterializedBuilderOutputs& dest,
    const MaterializedBuilderOutputs& src) {
  // LCOV_EXCL_START
  appendUniqueTermIDs(dest.inputs, src.inputs);  // LCOV_EXCL_LINE
  appendUniqueTermIDs(dest.outputs, src.outputs);  // LCOV_EXCL_LINE
  mergeBuilderTermVarIDs(dest.termDNLID2varID, src.termDNLID2varID);  // LCOV_EXCL_LINE
  for (const auto& [termID, expr] : src.outputExprByTerm) {  // LCOV_EXCL_LINE
    dest.outputExprByTerm.insert_or_assign(termID, expr);  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  for (const auto& [termID, info] : src.skippedOutputsByTerm) {  // LCOV_EXCL_LINE
    dest.skippedOutputsByTerm.emplace(termID, info);  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
// LCOV_EXCL_START
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

std::unordered_map<size_t, size_t> buildStableBuilderVarRemap(
    const std::vector<size_t>& sourceTermDNLID2varID,
    const std::vector<size_t>& stableTermDNLID2varID) {
  std::unordered_map<size_t, size_t> remap;
  const size_t termCount =
      std::min(sourceTermDNLID2varID.size(), stableTermDNLID2varID.size());
  for (size_t termID = 0; termID < termCount; ++termID) {
    const size_t sourceVarID = sourceTermDNLID2varID[termID];
    if (isUnassignedBuilderVarID(sourceVarID) || sourceVarID < 2) {
      continue;
    }
    const size_t stableVarID = stableTermDNLID2varID[termID];
    if (isUnassignedBuilderVarID(stableVarID)) {
      // LCOV_EXCL_START
      continue;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    remap.emplace(sourceVarID, stableVarID);
  }
  return remap;
}

bool varRemapChangesAnySymbol(const std::unordered_map<size_t, size_t>& remap) {
  for (const auto& [sourceVarID, stableVarID] : remap) {
    if (sourceVarID != stableVarID) {
      return true;
    }
  }
  return false;
}

MaterializedBuilderOutputs materializeBuilderOutputs(
    const std::vector<naja::DNL::DNLID>& requestedOutputs,
    const std::vector<naja::DNL::DNLID>& collectedInputs,
    const std::vector<size_t>& stableTermDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        collectedSkippedOutputs,
    bool secDiagEnabled,
    const char* topName,
    const char* phaseLabel,
    const LeafBoundary* boundary,
    bool modelXConstants,
    bool modelHighImpedance,
    bool readsPads) {
  MaterializedBuilderOutputs result;

  KEPLER_FORMAL::BuildPrimaryOutputClauses builder;
  builder.setRetainDnl(true);
  builder.setLeafBoundary(boundary);
  builder.setStopAtOpaqueInternalOutputs(true);
  builder.setModelXConstants(modelXConstants);
  builder.setModelHighImpedance(modelHighImpedance);
  builder.setReadsPads(readsPads);
  std::vector<naja::DNL::DNLID> normalizedRoots;
  normalizedRoots.reserve(requestedOutputs.size());
  std::unordered_map<naja::DNL::DNLID, std::vector<naja::DNL::DNLID>> requestedByRoot;
  std::unordered_set<naja::DNL::DNLID> seenRoots;
  std::unordered_set<naja::DNL::DNLID> nonTopRootsToBuild;
  auto* dnl = naja::DNL::get();
  size_t clockBufferRootPassthroughs = 0;
  const auto describeTerminal = [](const naja::DNL::DNLTerminalFull& terminal) {
    std::ostringstream oss;
    // Keep the debug label cheap: the full DNL instance path reconstruction is
    // surprisingly expensive on large designs and can dominate CVA6 diag runs.
    // The term ID is logged separately, so a compact model.pin[bit] label is
    // enough to correlate skipped roots back to the detailed skip reports.
    oss << terminal.getSnlBitTerm()->getDesign()->getName().getString() << "."
        << terminal.getSnlBitTerm()->getName().getString() << "["
        << terminal.getSnlBitTerm()->getBit() << "]";
    return oss.str();
  };
  const auto findBuildableOutputRoot = [&](naja::DNL::DNLID requestedTermID)
      -> std::optional<naja::DNL::DNLID> {
    std::unordered_set<naja::DNL::DNLID> visitedTerms;
    naja::DNL::DNLID currentTermID = requestedTermID;
    while (currentTermID != naja::DNL::DNLID_MAX &&
           visitedTerms.insert(currentTermID).second) {
      const auto& currentTerm = dnl->getDNLTerminalFromID(currentTermID);
      if (boundary && boundary->isInput(currentTermID)) {
        return currentTermID;
      }
      if (currentTerm.isNull()) {
        // LCOV_EXCL_START
        return std::nullopt;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      if (currentTerm.isTopPort() &&
          currentTerm.getSnlBitTerm()->getDirection() !=
              naja::NL::SNLBitTerm::Direction::Output) {
        return currentTermID;
      }
      if (currentTerm.getSnlBitTerm()->getDirection() ==
          naja::NL::SNLBitTerm::Direction::Output) {
        if (isClockTreeBufferCell(currentTerm)) {
          if (const auto sourceDriver =
                  getClockTreeBufferSourceDriverTerm(dnl, currentTerm)) {
            ++clockBufferRootPassthroughs;
            currentTermID = *sourceDriver;
            continue;
          }
        // LCOV_EXCL_START
        }  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP

        const auto& inst = currentTerm.getDNLInstance();
        auto* model = inst.getSNLModel();
        if (model != nullptr && NLDB0::isAssign(model)) {
          std::optional<naja::DNL::DNLID> passthroughDriver;
          for (auto* inputBitTerm : naja::NL::SNLDesignModeling::getCombinatorialInputs(
                   const_cast<naja::NL::SNLBitTerm*>(currentTerm.getSnlBitTerm()))) {
            if (inputBitTerm == nullptr ||
                inputBitTerm->getDirection() ==
                    naja::NL::SNLBitTerm::Direction::Output) {
              // LCOV_EXCL_START
              continue;  // LCOV_EXCL_LINE
              // LCOV_EXCL_STOP
            }
            const auto& inputTerm = inst.getTerminalFromBitTerm(inputBitTerm);
            if (inputTerm.isNull() || inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
              // LCOV_EXCL_START
              passthroughDriver.reset();  // LCOV_EXCL_LINE
              break;  // LCOV_EXCL_LINE
              // LCOV_EXCL_STOP
            }
            const auto& iso =
                dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
            if (iso.isConstant() || iso.getDrivers().size() != 1) {
              passthroughDriver.reset();
              break;
            }
            if (passthroughDriver.has_value()) {
              // LCOV_EXCL_START
              passthroughDriver.reset();  // LCOV_EXCL_LINE
              break;  // LCOV_EXCL_LINE
              // LCOV_EXCL_STOP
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
        // LCOV_EXCL_START
        return std::nullopt;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      if (iso.isConstant0() || iso.isConstant1()) {
        return currentTermID;
      }
      if (iso.isConstant() || iso.getDrivers().size() != 1) {
        // A cell pin on a net without a driver reads the unknown value of
        // that net, as a gate in front of the pin would.
        if (modelXConstants && modelHighImpedance && iso.getDrivers().empty() &&
            SNLLogicCloud::isLogicRead(currentTermID)) {
          return currentTermID;
        }
        return std::nullopt;
      }
      currentTermID = iso.getDrivers().front();
    }
    // LCOV_EXCL_START
    return std::nullopt;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  };
  for (const auto requestedTermID : requestedOutputs) {
    const auto rootTermID = findBuildableOutputRoot(requestedTermID);
    if (!rootTermID.has_value()) {
      continue;
    }
    const auto& rootTerm = dnl->getDNLTerminalFromID(*rootTermID);
    if (!(rootTerm.isTopPort() &&
          rootTerm.getSnlBitTerm()->getDirection() !=
              naja::NL::SNLBitTerm::Direction::Output) &&
        !(boundary && boundary->isInput(*rootTermID)) &&
        hasBuildableCombinationalRoot(dnl, *rootTermID, boundary)) {
      nonTopRootsToBuild.insert(*rootTermID);
    }
    requestedByRoot[*rootTermID].push_back(requestedTermID);
    const auto skippedIt = collectedSkippedOutputs.find(*rootTermID);
    if (skippedIt != collectedSkippedOutputs.end()) {
      // LCOV_EXCL_START
      result.skippedOutputsByTerm.emplace(*rootTermID, skippedIt->second);  // LCOV_EXCL_LINE
      continue;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (seenRoots.insert(*rootTermID).second) {
      normalizedRoots.push_back(*rootTermID);
    }
  }

  // A combinational dependency root can also appear in the carried boundary-input
  // set from an earlier extraction pass.  If we leave that root marked as a PI,
  // the cloud stops at the root instead of rebuilding its cone; clock-gated flops
  // then see their gated clock as a stale frontier rather than clk & enable.
  // Sequential state outputs must remain PIs here: they are the current-state
  // variables used by the transition relation and must not be rebuilt as logic.
  std::vector<naja::DNL::DNLID> materializationInputs;
  materializationInputs.reserve(collectedInputs.size());
  for (const auto inputTermID : collectedInputs) {
    if (nonTopRootsToBuild.find(inputTermID) != nonTopRootsToBuild.end()) {
      continue;
    }
    materializationInputs.push_back(inputTermID);
  }
  builder.setInputs(materializationInputs);

  // Structured memory dependencies are often internal roots that SEC needs
  // even when the generic boundary collector would not classify them as
  // outputs. Root input-side dependency pins at their single-driver source so
  // the clause builder sees the actual combinational producer instead of the
  // sink pin on the memory instance. If that cone hits a bad frontier, the root
  // is skipped and the dependent state/output is filtered later.
  builder.setOutputs(normalizedRoots);

  const bool traceDependencyRoots =
      secDiagEnabled &&
      std::string_view(phaseLabel).find("dependency build") !=
          std::string_view::npos;
  if (std::getenv("KEPLER_SEC_CLOCK_GATE_DIAG") != nullptr &&
      // LCOV_EXCL_START
      clockBufferRootPassthroughs != 0) {  // LCOV_EXCL_LINE
    std::fprintf(  // LCOV_EXCL_LINE
        stderr,  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
        "SEC diag: extract(%s) %s clock-buffer root passthroughs=%zu outputs=%zu\n",
        // LCOV_EXCL_START
        topName,  // LCOV_EXCL_LINE
        phaseLabel,  // LCOV_EXCL_LINE
        clockBufferRootPassthroughs,  // LCOV_EXCL_LINE
        normalizedRoots.size());  // LCOV_EXCL_LINE
    std::fflush(stderr);  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
  if (secDiagEnabled) {
    // Dependency batches on designs like CVA6 can include thousands of memory
    // pins. Logging every requested-to-root mapping is prohibitively expensive,
    // so the diagnostic path only prints summary begin/end markers here and
    // prints the detailed term mapping only for the roots that later skip.
    fprintf(
        stderr,
        "SEC diag: extract(%s) %s begin outputs=%zu\n",
        topName,
        phaseLabel,
        normalizedRoots.size());
    fflush(stderr);
  }
  builder.build();
  // BuildPrimaryOutputClauses owns a temporary DNL expansion and destroys the
  // singleton when build() completes. Rebuilding the full DNL here is very
  // expensive on CVA6, so only reacquire it when the detailed dependency-root
  // diagnostics actually need to print terminal names after the build.
  if (traceDependencyRoots) {
    dnl = naja::DNL::get();
  }
  if (secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) %s end outputs=%zu\n",
        topName,
        phaseLabel,
        normalizedRoots.size());
    fflush(stderr);
  }

  result.inputs = builder.getInputs();
  result.outputs = builder.getOutputs();
  result.unknownReadVars = builder.getUnknownReadVars();
  result.termDNLID2varID = stableTermDNLID2varID;
  mergeBuilderTermVarIDs(result.termDNLID2varID, builder.getTermDNLID2VarID());
  const auto stableVarRemap = buildStableBuilderVarRemap(
      builder.getTermDNLID2VarID(), result.termDNLID2varID);
  const bool needsStableVarRemap = varRemapChangesAnySymbol(stableVarRemap);
  for (const auto& [termID, info] : builder.getSkippedOutputs()) {
    result.skippedOutputsByTerm.emplace(termID, info);
  }
  if (traceDependencyRoots) {
    for (const auto& [rootTermID, skipInfo] : result.skippedOutputsByTerm) {
      const auto requestedIt = requestedByRoot.find(rootTermID);
      if (requestedIt == requestedByRoot.end()) {
        // LCOV_EXCL_START
        continue;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      const auto& rootTerm = dnl->getDNLTerminalFromID(rootTermID);
      for (const auto requestedTermID : requestedIt->second) {
        const auto& requestedTerm = dnl->getDNLTerminalFromID(requestedTermID);
        fprintf(
            stderr,
            "SEC diag: extract(%s) %s skipped requested=%s term=%zu root=%s term=%zu reason=%s detail=%s\n",
            topName,
            phaseLabel,
            describeTerminal(requestedTerm).c_str(),
            requestedTermID,
            describeTerminal(rootTerm).c_str(),
            rootTermID,
            describeBuilderSkippedOutputReason(skipInfo.reason),
            skipInfo.detail.c_str());
      }
    }
  }
  const auto& outputExprs = builder.getPOs();
  // All formulas in this materialized batch use the same builder-local to
  // stable-variable map. Reuse one memo across outputs so shared ASIC cones are
  // remapped once instead of once per requested root.
  std::unordered_map<BoolExpr*, BoolExpr*> stableRemapMemo;
  for (size_t i = 0; i < result.outputs.size(); ++i) {
    BoolExpr* expr = outputExprs[i];
    if (expr == nullptr || !expr->isValid()) {
      continue;
    }
    // Dependency materialization may temporarily remove internal roots from
    // the PI list to force cone rebuilding. That changes builder-local
    // variable IDs, so normalize every dependency formula back to the stable
    // SEC model variable space before the expression is shared with proofs.
    if (needsStableVarRemap) {
      expr = remapBoolExprVariables(expr, stableVarRemap, stableRemapMemo);
    }
    result.outputExprByTerm.emplace(result.outputs[i], expr);
    if (const auto requestedIt = requestedByRoot.find(result.outputs[i]);
        requestedIt != requestedByRoot.end()) {
      for (const auto requestedTermID : requestedIt->second) {
        result.outputExprByTerm.emplace(requestedTermID, expr);
      }
    }
  }

  std::vector<std::pair<naja::DNL::DNLID, BuilderSkippedOutputInfo>> skippedAliases(
      result.skippedOutputsByTerm.begin(), result.skippedOutputsByTerm.end());
  for (const auto& [rootTermID, info] : skippedAliases) {
    if (const auto requestedIt = requestedByRoot.find(rootTermID);
        requestedIt != requestedByRoot.end()) {
      for (const auto requestedTermID : requestedIt->second) {
        result.skippedOutputsByTerm.emplace(requestedTermID, info);
      }
    }
  }

  return result;
}

struct CandidateDependencyScratch {
  std::vector<const BoolExpr*> stack;
  std::vector<size_t> dependencies;
  std::unordered_map<const BoolExpr*, uint32_t> visitedEpochByNode;
  std::vector<uint32_t> emittedEpochByVarID;
  uint32_t currentEpoch = 1;
};

struct ThreadLocalDependencyState {
  CandidateDependencyScratch scratch;
  std::vector<std::vector<size_t>> dependenciesBySourceVarID;
};

const std::vector<size_t>& collectCandidateStateDependenciesFromExpr(
    BoolExpr* expr,
    const std::vector<uint8_t>& isCandidateStateVar,
    CandidateDependencyScratch& scratch) {
  scratch.dependencies.clear();
  if (expr == nullptr || !expr->isValid()) {
    // LCOV_EXCL_START
    return scratch.dependencies;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  // Skip propagation only needs candidate state support at the current root.
  // Sampling showed that calling BoolExpr::getSupportVars() here spent most of
  // the time reallocating temporary visited/support containers for every root.
  // Reusing epoch-tagged scratch storage keeps the low-memory behavior from the
  // cache removal while avoiding that repeated allocation churn.
  if (scratch.currentEpoch == std::numeric_limits<uint32_t>::max()) {
    // LCOV_EXCL_START
    scratch.visitedEpochByNode.clear();  // LCOV_EXCL_LINE
    std::fill(  // LCOV_EXCL_LINE
        scratch.emittedEpochByVarID.begin(),  // LCOV_EXCL_LINE
        scratch.emittedEpochByVarID.end(),  // LCOV_EXCL_LINE
        0);  // LCOV_EXCL_LINE
    scratch.currentEpoch = 1;  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
  const uint32_t epoch = scratch.currentEpoch++;

  scratch.stack.clear();
  scratch.stack.push_back(expr);
  while (!scratch.stack.empty()) {
    const BoolExpr* node = scratch.stack.back();
    scratch.stack.pop_back();
    if (node == nullptr) {
      // LCOV_EXCL_START
      continue;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    auto& visitedEpoch = scratch.visitedEpochByNode[node];
    if (visitedEpoch == epoch) {
      continue;  // LCOV_EXCL_LINE
    }
    visitedEpoch = epoch;

    switch (node->getOp()) {
      case Op::VAR: {
        const size_t symbol = node->getId();
        if (symbol >= 2 && symbol < isCandidateStateVar.size() &&
            isCandidateStateVar[symbol] != 0) {
          if (symbol >= scratch.emittedEpochByVarID.size()) {
            scratch.emittedEpochByVarID.resize(symbol + 1, 0);  // LCOV_EXCL_LINE
          }  // LCOV_EXCL_LINE
          auto& emittedEpoch = scratch.emittedEpochByVarID[symbol];
          if (emittedEpoch != epoch) {
            emittedEpoch = epoch;
            scratch.dependencies.push_back(symbol);
          }
        }
        break;
      }
      case Op::NOT:
        scratch.stack.push_back(node->getLeft());  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
      case Op::AND:
      case Op::OR:
      case Op::XOR:
        scratch.stack.push_back(node->getLeft());  // LCOV_EXCL_LINE
        scratch.stack.push_back(node->getRight());  // LCOV_EXCL_LINE
        break;  // LCOV_EXCL_LINE
      // LCOV_EXCL_START
      case Op::NONE:  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
      default:
        // LCOV_EXCL_START
        break;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
    }
  }
  return scratch.dependencies;
}

SignalKey getTerminalPathKey(const naja::DNL::DNLTerminalFull& terminal) {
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

// The net connected to an instance pin, named like the pin's display name
// but at the parent's level: the net lives in the instance's parent.
std::string getTerminalNetDisplayName(const naja::DNL::DNLTerminalFull& terminal) {
  const auto* instTerm = terminal.getSnlTerm();
  if (instTerm == nullptr) {
    return {};  // LCOV_EXCL_LINE: a state output is always an instance pin
  }
  const auto* net = instTerm->getNet();
  if (net == nullptr || net->getName().getString().empty()) {
    return {};
  }
  std::ostringstream oss;
  const auto pathNames = terminal.getDNLInstance().getPath().getPathNames();
  for (size_t i = 0; i + 1 < pathNames.size(); ++i) {
    oss << pathNames[i].getString() << ".";
  }
  oss << net->getName().getString();
  if (const auto* bit = dynamic_cast<const naja::NL::SNLBusNetBit*>(net)) {
    oss << "[" << bit->getBit() << "]";
  }
  return oss.str();
}

ConnectivitySkipInfo makeOpaqueInternalSkip(
    const naja::DNL::DNLTerminalFull& terminal,
    std::string reason) {
  std::string instance = terminal.getDNLInstance().getFullPath();
  while (!instance.empty() &&
         (instance.back() == '/' || instance.back() == '.')) {
    instance.pop_back();
  }
  if (instance.empty()) {
    instance = "<unnamed internal instance>";  // LCOV_EXCL_LINE
  }
  std::ostringstream detail;
  detail << "opaque internal cell `" << instance << "`";
  if (const auto* model = terminal.getDNLInstance().getSNLModel()) {
    detail << " (model `" << model->getName().getString() << "`)";
  }
  detail << " pin `" << terminal.getSnlBitTerm()->getName().getString()
         << "[" << terminal.getSnlBitTerm()->getBit() << "]`: " << reason;
  return makeOpaqueInternalSkip(detail.str());
}

ConnectivitySkipInfo makeOpaqueInternalSkip(std::string detail) {
  return ConnectivitySkipInfo{
      ConnectivitySkipOrigin::OpaqueInternal,
      std::move(detail),
  };
}

std::string normalizePinName(const std::string& name) {
  std::string normalized = name;
  for (char& ch : normalized) {
    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
  }
  return normalized;
}

bool hasSuffix(const std::string& value, const std::string& suffix) {
  return value.size() >= suffix.size() &&
         value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

std::optional<std::pair<size_t, bool>> getStateOutputReference(
    const naja::NL::SNLDesignModeling::BooleanExpression& expression) {
  using Operator =
      naja::NL::SNLDesignModeling::BooleanExpression::Operator;
  if (!expression.isValid()) {
    return std::nullopt;
  }
  const auto* node = &expression.nodes[expression.root];
  bool complemented = false;
  if (node->operation == Operator::Not && node->operands.size() == 1 &&
      node->operands.front() < expression.nodes.size()) {
    complemented = true;
    node = &expression.nodes[node->operands.front()];
  }
  if (node->operation != Operator::State) {
    return std::nullopt;
  }
  return std::pair<size_t, bool>{node->state, complemented};
}

bool isSequentialStateOutput(const naja::DNL::DNLTerminalFull& term) {
  if (term.isTopPort()) {
    return false;
  }
  return !naja::NL::SNLDesignModeling::getOutputRelatedClocks(
              term.getSnlBitTerm())
              .empty();
}

bool isSequentialNextStateInput(const naja::DNL::DNLTerminalFull& term) {
  if (term.isTopPort()) {
    // LCOV_EXCL_START
    return false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  return !naja::NL::SNLDesignModeling::getInputRelatedClocks(
              term.getSnlBitTerm())
              .empty();
}

bool isConstantInternalOutputTerm(const naja::DNL::DNLTerminalFull& term) {
  if (term.isNull() || term.isTopPort() ||
      term.getSnlBitTerm()->getDirection() !=
          naja::NL::SNLBitTerm::Direction::Output) {
    return false;
  }

  const auto& instance = term.getDNLInstance();
  const auto* model = instance.getSNLModel();
  if (model == nullptr) {
    // LCOV_EXCL_START
    return false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  const auto truthTable = naja::NL::SNLDesignModeling::getTruthTable(
      instance.getSNLInstance(), term.getSnlBitTerm()->getOrderID());
  if (truthTable.isInitialized() && (truthTable.all0() || truthTable.all1())) {
    return true;
  }

  const std::string pinName = normalizePinName(term.getSnlBitTerm()->getName().getString());
  const std::string modelName = normalizePinName(model->getName().getString());
  return (pinName == "LO" || pinName == "HI") &&
         // LCOV_EXCL_START
         (modelName.find("CONB") != std::string::npos ||  // LCOV_EXCL_LINE
          modelName.find("TIE") != std::string::npos);  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
}

// The clock of a register, a latch or a memory port, by variable, and the
// value it has when the state takes its data.
struct OwnClock {
  size_t varID = 0;
  bool level = true;

  OwnClock opposite() const { return {varID, !level}; }
};

// The clocks that state reads as data. A register runs after the change of
// its clock that wakes it, so it reads its own clock as that edge left it: 1
// after a rising edge and 0 after a falling one (IEEE 1800-2017, 9.4.2; Lööw,
// "The Simulation Semantics of Synthesisable Verilog", arXiv 2502.19348,
// section 3). A latch reads its own clock at the level that opens it (9.2.2.3).
// Logic between the clock and the register is taken as settled. Any other
// clock is a signal like the other inputs, with the value it has in the step.
class ClockValueReader {
 public:
  ClockValueReader(const SequentialDesignModel& model,
                   const std::unordered_set<size_t>& carrierVarIDs,
                   const std::unordered_map<size_t, ClockEvent>& eventByVarID)
      : model_(model), carrierVarIDs_(carrierVarIDs),
        eventByVarID_(eventByVarID) {}

  // Forgets what was read, once more clock signals are known.
  void clear() { readsByClock_.clear(); }

  // The clock of state whose clock pin is `clock`, when one signal decides
  // its value at the edge.
  std::optional<OwnClock> ownClock(
      BoolExpr* clock, const std::optional<ClockEvent>& event) const {
    if (event.has_value()) {
      const auto varIt = model_.inputVarByKey.find(event->domain);
      return varIt == model_.inputVarByKey.end()
                 ? std::nullopt
                 : std::optional<OwnClock>(OwnClock{
                       varIt->second, event->phase == ClockPhase::Pos});
    }
    bool level = true;
    while (clock != nullptr && clock->getOp() == Op::NOT) {
      clock = clock->getLeft();
      level = !level;
    }
    return clock == nullptr || clock->getOp() != Op::VAR || clock->getId() < 2
               ? std::nullopt
               : std::optional<OwnClock>(OwnClock{clock->getId(), level});
  }

  // `expr` as state on the clock `own` reads it.
  BoolExpr* read(BoolExpr* expr, const std::optional<OwnClock>& own) {
    if (expr == nullptr || (carrierVarIDs_.empty() && !own.has_value())) {
      return expr;
    }
    const auto key = own.has_value() ? std::make_pair(own->varID, own->level)
                                     : std::make_pair(size_t{0}, false);
    auto [readIt, isNew] = readsByClock_.try_emplace(key);
    auto& [values, memo] = readIt->second;
    if (isNew) {
      fillValues(own, values);
    }
    BoolExpr* value = substituteBoolExprVariableExpressions(expr, values, memo);
    // Most registers read no clock: their formula stays as it was built.
    return value == expr ? expr : BoolExpr::simplify(value);
  }

  bool readsClock(BoolExpr* expr, const std::optional<OwnClock>& own) const {
    const auto vars = expr->getSupportVars();
    return std::any_of(vars.begin(), vars.end(), [&](const auto varID) {
      return carrierVarIDs_.contains(varID) ||
             (own.has_value() && own->varID == varID);
    });
  }

 private:
  void fillValues(const std::optional<OwnClock>& own,
                  std::unordered_map<size_t, BoolExpr*>& values) const {
    if (own.has_value()) {
      values.emplace(own->varID, own->level ? BoolExpr::createTrue()
                                            : BoolExpr::createFalse());
    }
    for (const auto varID : carrierVarIDs_) {
      // A signal that carries a clock, or its inverse, reads as that clock.
      const auto eventIt = eventByVarID_.find(varID);
      if (eventIt == eventByVarID_.end()) {
        continue;
      }
      const auto clockIt = model_.inputVarByKey.find(eventIt->second.domain);
      if (clockIt == model_.inputVarByKey.end() || clockIt->second == varID) {
        continue;
      }
      const auto ownIt = values.find(clockIt->second);
      BoolExpr* clock = ownIt == values.end() ? BoolExpr::Var(clockIt->second)
                                              : ownIt->second;
      values.emplace(varID, eventIt->second.phase == ClockPhase::Pos
                                ? clock
                                : BoolExpr::Not(clock));
    }
  }

  struct Reads {
    std::unordered_map<size_t, BoolExpr*> values;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
  };

  const SequentialDesignModel& model_;
  const std::unordered_set<size_t>& carrierVarIDs_;
  const std::unordered_map<size_t, ClockEvent>& eventByVarID_;
  std::map<std::pair<size_t, bool>, Reads> readsByClock_;
};

BoolExpr* buildSequentialModelExpr(
    const naja::NL::SNLDesignModeling::BooleanExpression& expression,
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const naja::NL::SNLBitTerm* tiedToOne = nullptr) {
  using Operator =
      naja::NL::SNLDesignModeling::BooleanExpression::Operator;
  // Pending expressions are validated before construction. These checks keep
  // the internal builder contract explicit if that ordering changes.
  if (!expression.isValid()) {
    // LCOV_EXCL_START
    throw std::runtime_error("Invalid Naja sequential expression");
    // LCOV_EXCL_STOP
  }
  std::vector<BoolExpr*> memo(expression.nodes.size(), nullptr);
  std::function<BoolExpr*(size_t)> buildNode = [&](size_t nodeID) -> BoolExpr* {
    if (nodeID >= expression.nodes.size()) {
      // LCOV_EXCL_START
      throw std::runtime_error("Sequential expression operand is out of range");
      // LCOV_EXCL_STOP
    }
    if (memo[nodeID] != nullptr) {
      return memo[nodeID];
    }
    const auto& node = expression.nodes[nodeID];
    BoolExpr* result = nullptr;
    if (node.operation == Operator::Constant) {
      result = node.constant ? BoolExpr::createTrue() : BoolExpr::createFalse();
    } else if (node.operation == Operator::Term && node.term == tiedToOne) {
      result = BoolExpr::createTrue();
    } else if (node.operation == Operator::Term) {
      const auto termIt = pending.modelTermIDs.find(node.term);
      if (termIt == pending.modelTermIDs.end()) {
        // LCOV_EXCL_START
        throw std::runtime_error("Sequential expression references an unmapped terminal");
        // LCOV_EXCL_STOP
      }
      // Requested sequential terminals are materialized before expression
      // construction, leaving the direct-variable fallback defensive only.
      const auto exprIt = outputExprByTerm.find(termIt->second.termID);
      if (exprIt != outputExprByTerm.end()) {
        result = exprIt->second;
      // LCOV_EXCL_START
      } else if (termIt->second.termID < termDNLID2varID.size() &&
                 termDNLID2varID[termIt->second.termID] !=
                     static_cast<size_t>(-1) &&
                 termDNLID2varID[termIt->second.termID] >= 2) {
        result = BoolExpr::Var(termDNLID2varID[termIt->second.termID]);
      // LCOV_EXCL_STOP
      } else {
        // LCOV_EXCL_START
        throw std::runtime_error(
            "Missing combinational expression for sequential terminal");
        // LCOV_EXCL_STOP
      }
    } else if (node.operation == Operator::State) {
      if (node.state >= pending.stateReferences.size()) {
        // LCOV_EXCL_START
        throw std::runtime_error("Sequential expression state is out of range");
        // LCOV_EXCL_STOP
      }
      const auto& state = pending.stateReferences[node.state];
      if (state.termID >= termDNLID2varID.size() ||
          termDNLID2varID[state.termID] == static_cast<size_t>(-1) ||
          termDNLID2varID[state.termID] < 2) {
        throw std::runtime_error("Sequential state bit was mapped to a constant");
      }
      result = BoolExpr::Var(termDNLID2varID[state.termID]);
      if (state.complemented) {
        result = BoolExpr::Not(result);
      }
    } else {
      std::vector<BoolExpr*> operands;
      operands.reserve(node.operands.size());
      for (const auto operand : node.operands) {
        operands.push_back(buildNode(operand));
      }
      if (node.operation == Operator::Not) {
        if (operands.size() != 1) {
          throw std::runtime_error("Sequential NOT expression has invalid arity");
        }
        result = BoolExpr::Not(operands.front());
      } else {
        if (operands.empty()) {
          throw std::runtime_error("Sequential expression has no operands");
        }
        result = operands.front();
        for (size_t index = 1; index < operands.size(); ++index) {
          if (node.operation == Operator::And) {
            result = BoolExpr::And(result, operands[index]);
          } else if (node.operation == Operator::Or) {
            result = BoolExpr::Or(result, operands[index]);
          } else if (node.operation == Operator::Xor) {
            result = BoolExpr::Xor(result, operands[index]);
          } else {
            throw std::runtime_error("Unsupported sequential expression operator");
          }
        }
      }
    }
    memo[nodeID] = result;
    return result;
  };
  return buildNode(expression.root);
}

BoolExpr* buildPendingClockExpr(
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  if (pending.clockedOn == nullptr) {
    return nullptr;
  }
  return buildSequentialModelExpr(
      *pending.clockedOn, pending, termDNLID2varID, outputExprByTerm);
}

bool pendingClockTermsArePureCarriers(
    const PendingTransition& pending,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs) {
  if (pending.clockTermIDs.empty()) {
    // LCOV_EXCL_START
    return false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  for (const auto& clockTerm : pending.clockTermIDs) {
    if (pureClockCarrierTermIDs.find(clockTerm.termID) ==
        pureClockCarrierTermIDs.end()) {
      return false;
    }
  }
  return true;
}

BoolExpr* getLocalClockEnableExpr(
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_set<size_t>& topClockCarrierVarIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  if (pending.clockTermIDs.empty()) {
    // LCOV_EXCL_START
    return nullptr;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  // CTS-only clock trees can be materialized as internal output expressions that
  // do not own a stable boundary variable.  The structural pure-clock term set is
  // therefore the authoritative "this is just a clock" signal for these pins.
  if (pendingClockTermsArePureCarriers(pending, pureClockCarrierTermIDs)) {
    return nullptr;
  }
  if (topClockCarrierVarIDs.empty()) {
    // LCOV_EXCL_START
    return nullptr;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  BoolExpr* clockExpr =
      buildPendingClockExpr(pending, termDNLID2varID, outputExprByTerm);
  if (clockExpr == nullptr) {
    // LCOV_EXCL_START
    return nullptr;
    // LCOV_EXCL_STOP
  }

  if (const auto event =
          classifyClockEventExpression(clockExpr, clockEventByCarrierVarID)) {
    return clockEventIsUngated(*event) ? nullptr : event->enable;
  }

  // A clock expression that is not a recognized clock event must not become a
  // clock enable: that gates this design's flops while the other design's
  // identical flops stay ungated, and SEC then reports a false difference.
  // Treat the pin as an ungated clock instead.
  (void)topClockCarrierVarIDs;
  return nullptr;
}

std::optional<std::string> getPendingTransitionUnsupportedReason(
    const PendingTransition& pending,
    const std::unordered_map<naja::DNL::DNLID, SignalKey>& inputKeyByTerm,
    const std::unordered_map<SignalKey, ConnectivitySkipInfo, SignalKeyHash>&
        skipInfoByKey) {
  using Expression = naja::NL::SNLDesignModeling::BooleanExpression;
  using Operator = Expression::Operator;
  if (pending.sequentialState == nullptr || pending.clockedOn == nullptr) {
    // LCOV_EXCL_START
    return "Missing Naja sequential model";
    // LCOV_EXCL_STOP
  }
  if (pending.modelStateIndex >= pending.stateReferences.size()) {
    // LCOV_EXCL_START
    return "Naja sequential state has no physical output";
    // LCOV_EXCL_STOP
  }
  auto validate = [&](const Expression& expression)
      -> std::optional<std::string> {
    if (!expression.isValid()) {
      return "Invalid Naja sequential expression";
    }
    for (const auto& node : expression.nodes) {
      if (node.operation == Operator::Term &&
          pending.modelTermIDs.find(node.term) == pending.modelTermIDs.end()) {
        return "Naja sequential expression references an unmapped terminal";
      }
      if (node.operation == Operator::State &&
          node.state >= pending.stateReferences.size()) {
        return "Naja sequential expression references an unmapped state";
      }
      if (node.operation == Operator::State &&
          pending.stateReferences[node.state].termID ==
              naja::DNL::DNLID_MAX) {
        return "Naja sequential expression references a state without a "
               "modelable output";
      }
      if (node.operation == Operator::State) {
        const auto keyIt = inputKeyByTerm.find(
            pending.stateReferences[node.state].termID);
        if (keyIt != inputKeyByTerm.end()) {
          const auto skipIt = skipInfoByKey.find(keyIt->second);
          if (skipIt != skipInfoByKey.end() &&
              skipIt->second.origin == ConnectivitySkipOrigin::OpaqueInternal) {
            return "Naja sequential expression depends on " +
                   skipIt->second.detail;
          }
        }
      }
      for (const auto operand : node.operands) {
        if (operand >= expression.nodes.size()) {
          return "Naja sequential expression operand is out of range";
        }
      }
      if (node.operation == Operator::Not && node.operands.size() != 1) {
        return "Naja sequential NOT expression has invalid arity";
      }
    }
    return std::nullopt;
  };
  if (auto reason = validate(pending.sequentialState->nextState)) {
    return reason;
  }
  if (pending.sequentialState->clear.has_value()) {
    if (auto reason = validate(*pending.sequentialState->clear)) {
      return reason;
    }
  }
  if (pending.sequentialState->preset.has_value()) {
    if (auto reason = validate(*pending.sequentialState->preset)) {
      return reason;
    }
  }
  if (auto reason = validate(*pending.clockedOn)) {
    return reason;
  }
  if (pending.sequentialState->clear.has_value() &&
      pending.sequentialState->preset.has_value() &&
      pending.sequentialState->clearPresetValue ==
          naja::NL::SNLDesignModeling::SequentialState::ClearPresetValue::Unknown) {
    return "Unsupported unknown simultaneous clear/preset value";
  }
  return std::nullopt;
}

std::vector<std::pair<const naja::NL::SNLBitTerm*, PendingPinTerm>>
getPendingUpdateTerms(const PendingTransition& pending) {
  std::vector<std::pair<const naja::NL::SNLBitTerm*, PendingPinTerm>> terms;
  std::unordered_set<const naja::NL::SNLBitTerm*> seen;
  auto append = [&](const naja::NL::SNLDesignModeling::BooleanExpression& expression) {
    using Operator =
        naja::NL::SNLDesignModeling::BooleanExpression::Operator;
    for (const auto& node : expression.nodes) {
      if (node.operation != Operator::Term || !seen.insert(node.term).second) {
        continue;
      }
      const auto termIt = pending.modelTermIDs.find(node.term);
      if (termIt != pending.modelTermIDs.end()) {
        terms.emplace_back(node.term, termIt->second);
      }
    }
  };
  append(pending.sequentialState->nextState);
  if (pending.sequentialState->clear.has_value()) {
    append(*pending.sequentialState->clear);
  }
  if (pending.sequentialState->preset.has_value()) {
    append(*pending.sequentialState->preset);
  }
  return terms;
}

BoolExpr* buildNextStateExpr(
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_set<size_t>& topClockCarrierVarIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    ClockValueReader& clocks,
    bool stepIsClockCycle,
    BoolExpr** holdWithoutEdge = nullptr,
    AsyncStateControl* asyncControl = nullptr,
    GatedClock* gatedClock = nullptr,
    RegionUpdate* regionUpdate = nullptr,
    StatePins* pins = nullptr) {
  const auto& currentReference =
      pending.stateReferences.at(pending.modelStateIndex);
  if (currentReference.termID >= termDNLID2varID.size() ||
      termDNLID2varID[currentReference.termID] == static_cast<size_t>(-1) ||
      termDNLID2varID[currentReference.termID] < 2) {
    // LCOV_EXCL_START
    throw std::runtime_error("Sequential state bit was mapped to a constant");
    // LCOV_EXCL_STOP
  }
  BoolExpr* current = BoolExpr::Var(termDNLID2varID[currentReference.termID]);
  if (currentReference.complemented) {
    current = BoolExpr::Not(current);
  }
  BoolExpr* next = buildSequentialModelExpr(
      pending.sequentialState->nextState,
      pending,
      termDNLID2varID,
      outputExprByTerm);

  BoolExpr* loadedByPins = next;
  BoolExpr* ungated = pending.isLatch ? next : nullptr;
  BoolExpr* gate = BoolExpr::createTrue();
  if (BoolExpr* clockEnable =
          getLocalClockEnableExpr(
              pending,
              termDNLID2varID,
              pureClockCarrierTermIDs,
              topClockCarrierVarIDs,
              clockEventByCarrierVarID,
              outputExprByTerm)) {
    ungated = next;
    gate = clockEnable;
    next = BoolExpr::Or(
        BoolExpr::And(clockEnable, next),
        BoolExpr::And(BoolExpr::Not(clockEnable), current));
  }

  auto makeIteExpr = [](BoolExpr* condition,
                        BoolExpr* whenTrue,
                        BoolExpr* whenFalse) {
    return BoolExpr::Or(
        BoolExpr::And(condition, whenTrue),
        BoolExpr::And(BoolExpr::Not(condition), whenFalse));
  };
  BoolExpr* clear = pending.sequentialState->clear.has_value()
      ? buildSequentialModelExpr(
            *pending.sequentialState->clear,
            pending,
            termDNLID2varID,
            outputExprByTerm)
      : nullptr;
  BoolExpr* preset = pending.sequentialState->preset.has_value()
      ? buildSequentialModelExpr(
            *pending.sequentialState->preset,
            pending,
            termDNLID2varID,
            outputExprByTerm)
      : nullptr;
  // An asynchronous clear or preset acts whether or not the clock has an
  // edge; a synchronous one, which naja keeps in the same field, only at an
  // edge.
  const auto isSynchronous =
      [](const naja::NL::SNLDesignModeling::BooleanExpression& expression) {
        for (const auto& node : expression.nodes) {
          if (node.term != nullptr &&
              (naja::NL::SNLDesignModeling::isSyncReset(node.term) ||
               naja::NL::SNLDesignModeling::isSyncSet(node.term))) {
            return true;
          }
        }
        return false;
      };
  const auto applyClearPreset = [&](BoolExpr* value,
                                    BoolExpr* clear,
                                    BoolExpr* preset,
                                    BoolExpr* current) {
    if (clear != nullptr && preset != nullptr) {
      BoolExpr* simultaneous = nullptr;
      using Value = naja::NL::SNLDesignModeling::SequentialState::ClearPresetValue;
      switch (pending.sequentialState->clearPresetValue) {
        case Value::Zero: simultaneous = BoolExpr::createFalse(); break;
        case Value::One: simultaneous = BoolExpr::createTrue(); break;
        case Value::Hold: simultaneous = current; break;
        case Value::Toggle: simultaneous = BoolExpr::Not(current); break;
        case Value::Unknown:
          throw std::runtime_error("Unknown simultaneous clear/preset value");
      }
      return makeIteExpr(
          clear,
          makeIteExpr(preset, simultaneous, BoolExpr::createFalse()),
          makeIteExpr(preset, BoolExpr::createTrue(), value));
    }
    if (clear != nullptr) {
      return makeIteExpr(clear, BoolExpr::createFalse(), value);
    }
    if (preset != nullptr) {
      return makeIteExpr(preset, BoolExpr::createTrue(), value);
    }
    return value;
  };
  next = applyClearPreset(next, clear, preset, current);
  BoolExpr* asyncClear =
      clear != nullptr && isSynchronous(*pending.sequentialState->clear)
          ? nullptr
          : clear;
  BoolExpr* asyncPreset =
      preset != nullptr && isSynchronous(*pending.sequentialState->preset)
          ? nullptr
          : preset;
  BoolExpr* hold = applyClearPreset(current, asyncClear, asyncPreset, current);
  BoolExpr* clockExpr =
      buildPendingClockExpr(pending, termDNLID2varID, outputExprByTerm);
  if (pins != nullptr) {
    *pins = {clockExpr,
             applyClearPreset(loadedByPins, asyncClear == nullptr ? clear : nullptr,
                              asyncPreset == nullptr ? preset : nullptr, current),
             asyncClear, asyncPreset, pending.stateOutputIsComplemented,
             pending.isLatch};
  }
  const auto ownClock = clocks.ownClock(
      clockExpr,
      classifyClockEventExpression(clockExpr, clockEventByCarrierVarID));
  if (gatedClock != nullptr && ungated != nullptr) {
    ungated = applyClearPreset(ungated, clear, preset, current);
    gatedClock->pin = clocks.read(clockExpr, std::nullopt);
    gatedClock->data = clocks.read(
        pending.stateOutputIsComplemented ? BoolExpr::Not(ungated) : ungated,
        std::nullopt);
  }
  if (regionUpdate != nullptr) {
    regionUpdate->region = pending.region;
  }
  if (regionUpdate != nullptr && !pending.isLatch &&
      pending.region != naja::NL::NLDB0::UpdateRegion::Design) {
    // The enable of a signal of a clocking block is the condition of its event.
    const naja::NL::SNLBitTerm* condition = nullptr;
    if (pending.region == naja::NL::NLDB0::UpdateRegion::Sample) {
      for (const auto& [term, _] : pending.modelTermIDs) {
        if (naja::NL::SNLDesignModeling::getTermRole(term) ==
            naja::NL::SNLDesignModeling::SNLTermRole::Enable) {
          condition = term;
        }
      }
    }
    regionUpdate->gate = clocks.read(gate, std::nullopt);
    regionUpdate->condition =
        condition == nullptr
            ? BoolExpr::createTrue()
            : clocks.read(outputExprByTerm.at(
                              pending.modelTermIDs.at(condition).termID),
                          ownClock);
    BoolExpr* loaded = applyClearPreset(
        buildSequentialModelExpr(pending.sequentialState->nextState, pending,
                                 termDNLID2varID, outputExprByTerm, condition),
        asyncClear == nullptr ? clear : nullptr,
        asyncPreset == nullptr ? preset : nullptr, current);
    regionUpdate->data = clocks.read(
        pending.stateOutputIsComplemented ? BoolExpr::Not(loaded) : loaded,
        std::nullopt);
  }
  next = clocks.read(next, ownClock);
  if (stepIsClockCycle && ownClock.has_value() &&
      (asyncClear != nullptr || asyncPreset != nullptr)) {
    // A clear or preset made from the clock also acts in the half of the
    // cycle that follows, when the clock has its other value: its own edge
    // wakes the register there (IEEE 1800-2017, 9.4.2). One step of the model
    // stands for both halves (T. Melham, "Formalizing abstraction mechanisms
    // for hardware verification in higher order logic", UCAM-CL-TR-201, 1990,
    // section 3.1.3).
    const auto otherHalf = ownClock->opposite();
    BoolExpr* laterClear = clocks.read(asyncClear, otherHalf);
    BoolExpr* laterPreset = clocks.read(asyncPreset, otherHalf);
    if (laterClear != clocks.read(asyncClear, ownClock) ||
        laterPreset != clocks.read(asyncPreset, ownClock)) {
      next = applyClearPreset(next, laterClear, laterPreset, next);
    }
  }
  if (asyncControl != nullptr &&
      (asyncClear != nullptr || asyncPreset != nullptr)) {
    // The value while the clear or the preset is active.
    BoolExpr* whileActive =
        asyncClear == nullptr
            ? BoolExpr::createTrue()
            : asyncPreset == nullptr
                  ? BoolExpr::createFalse()
                  : applyClearPreset(BoolExpr::createTrue(), asyncClear,
                                     asyncPreset, current);
    asyncControl->active = asyncClear == nullptr
                               ? asyncPreset
                               : asyncPreset == nullptr
                                     ? asyncClear
                                     : BoolExpr::Or(asyncClear, asyncPreset);
    asyncControl->value = pending.stateOutputIsComplemented
                              ? BoolExpr::Not(whileActive)
                              : whileActive;
  }

  if (pending.stateOutputIsComplemented) {
    next = BoolExpr::Not(next);
    hold = BoolExpr::Not(hold);
  }

  if (holdWithoutEdge != nullptr) {
    *holdWithoutEdge = clocks.read(hold, std::nullopt);
  }
  return next;
// LCOV_EXCL_START
}  // LCOV_EXCL_LINE
// LCOV_EXCL_STOP

BoolExpr* makeAndChain(const std::vector<BoolExpr*>& exprs) {
  if (exprs.empty()) {
    // LCOV_EXCL_START
    return BoolExpr::createTrue();  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }
  BoolExpr* result = exprs.front();
  for (size_t index = 1; index < exprs.size(); ++index) {
    result = BoolExpr::And(result, exprs[index]);
  }
  return result;
}

BoolExpr* makeIte(BoolExpr* condition, BoolExpr* whenTrue, BoolExpr* whenFalse) {
  return BoolExpr::Or(
      BoolExpr::And(condition, whenTrue),
      BoolExpr::And(BoolExpr::Not(condition), whenFalse));
}

BoolExpr* buildAddressEqualsExpr(
    const std::vector<BoolExpr*>& addressBits,
    size_t addressValue) {
  std::vector<BoolExpr*> equalities;
  equalities.reserve(addressBits.size());
  for (size_t bitIndex = 0; bitIndex < addressBits.size(); ++bitIndex) {
    const bool expected = ((addressValue >> bitIndex) & size_t{1}) != 0;
    equalities.push_back(expected ? addressBits[bitIndex]
                                  : BoolExpr::Not(addressBits[bitIndex]));
  }
  return makeAndChain(equalities);
}

std::string normalizeSignalBaseName(const std::string& name) {
  std::string base = name;
  const auto bracket = base.find('[');
  if (bracket != std::string::npos) {
    base = base.substr(0, bracket);
  }
  return normalizePinName(base);
}

std::vector<std::string> clockNameCandidates(const std::string& displayName) {
  const std::string normalized = normalizeSignalBaseName(displayName);
  std::vector<std::string> candidates = {normalized};
  if (hasSuffix(normalized, "_IN")) {
    candidates.push_back(normalized.substr(0, normalized.size() - 3));
  }
  if (hasSuffix(normalized, "_I")) {
    candidates.push_back(normalized.substr(0, normalized.size() - 2));
  }
  return candidates;
}

// LCOV_EXCL_START
bool isTopClockCarrierName(const std::string& displayName) {
// LCOV_EXCL_STOP
  for (const auto& candidate : clockNameCandidates(displayName)) {
    if (candidate == "CLK" || candidate == "CLOCK" || candidate == "CK" ||
        hasSuffix(candidate, "_CLK") || hasSuffix(candidate, "_CLOCK")) {
      return true;
    }
  }
  // LCOV_EXCL_START
  return false;
  // LCOV_EXCL_STOP
}

bool isClockTreeCarrierBoundaryName(const std::string& displayName) {
  const std::string normalized = normalizePinName(displayName);
  if (normalized.find("CLOCK_GATE") != std::string::npos ||
      normalized.find("EN_LATCH") != std::string::npos) {
    // LCOV_EXCL_START
    return false;
    // LCOV_EXCL_STOP
  }
  return normalized.find("CLKBUF") != std::string::npos ||
         normalized.find("CLKLOAD") != std::string::npos ||
         normalized.find("CLKNET") != std::string::npos ||
         normalized.find("_CLK.") != std::string::npos ||
         normalized.find("_CLOCK.") != std::string::npos;
}

bool isClockTreeCarrierTerminalName(const naja::DNL::DNLTerminalFull& term) {
  if (term.isNull()) {
    return false;  // LCOV_EXCL_LINE
  }
  if (isClockTreeCarrierBoundaryName(getTerminalDisplayName(term))) {
    return true;
  }
  if (isClockTreeCarrierBoundaryName(
          term.getSnlBitTerm()->getName().getString())) {
    return true;  // LCOV_EXCL_LINE
  }

  const auto& instance = term.getDNLInstance();
  // LCOV_EXCL_START
  if (const auto* snlInstance = instance.getSNLInstance();
  // LCOV_EXCL_STOP
      snlInstance != nullptr &&
      isClockTreeCarrierBoundaryName(snlInstance->getName().getString())) {
    return true;  // LCOV_EXCL_LINE
  }
  return false;
// LCOV_EXCL_START
}
// LCOV_EXCL_STOP

bool isClockTreeBufferCellName(const std::string& name) {
  const std::string normalized = normalizePinName(name);
  if (normalized.find("CLOCK_GATE") != std::string::npos ||
      normalized.find("EN_LATCH") != std::string::npos) {
    return false;
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP
  return normalized.find("CLKBUF") != std::string::npos ||
         normalized.find("CLKLOAD") != std::string::npos;
}

// LCOV_EXCL_START
bool isClockTreeBufferCell(const naja::DNL::DNLTerminalFull& term) {
// LCOV_EXCL_STOP
  if (term.isNull() || term.isTopPort()) {
    return false;  // LCOV_EXCL_LINE
  }

  // CTS tools may keep a generic BUF/INV library cell while marking only the
  // placed instance or flattened DNL path as clkbuf/clkload.  Use that path
  // marker so routed clock leaves are not mis-modeled as SEC clock enables.
  // Library model names alone are not enough: sky130hs also uses clkbuf cells
  // as ordinary routed data buffers.
  if (isClockTreeCarrierTerminalName(term)) {
    return true;
  }

// LCOV_EXCL_START


// LCOV_EXCL_STOP
  if (isClockTreeBufferCellName(term.getSnlBitTerm()->getName().getString())) {
    return true;  // LCOV_EXCL_LINE
  }

  // LCOV_EXCL_START
  const auto& instance = term.getDNLInstance();
  // LCOV_EXCL_STOP
  if (const auto* snlInstance = instance.getSNLInstance();
      snlInstance != nullptr &&
      isClockTreeBufferCellName(snlInstance->getName().getString())) {
    return true;  // LCOV_EXCL_LINE
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP

  return false;
}

bool isPotentialClockTreeBufferCell(const naja::DNL::DNLTerminalFull& term) {
  if (isClockTreeBufferCell(term)) {
    return true;
  }
  if (term.isNull() || term.isTopPort()) {
    return false;  // LCOV_EXCL_LINE
  }

  // Only the source-tracing structural pass may use the library model name:
  // the candidate becomes a clock carrier only if it recursively reaches a top
  // clock. Generic cone passthrough must not erase data-path clkbuf cells.
  const auto& instance = term.getDNLInstance();
  if (const auto* model = instance.getSNLModel();
      model != nullptr && isClockTreeBufferCellName(model->getName().getString())) {
    return true;
  }
  return false;
}

// LCOV_EXCL_START
std::optional<naja::DNL::DNLID> getSingleInputDriverTerm(
// LCOV_EXCL_STOP
    naja::DNL::DNLFull* dnl,
    const naja::DNL::DNLInstanceFull& instance,
    const naja::NL::SNLBitTerm* inputBitTerm) {
  if (dnl == nullptr || inputBitTerm == nullptr) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }

  const auto& inputTerm = instance.getTerminalFromBitTerm(inputBitTerm);
  if (inputTerm.isNull() || inputTerm.getIsoID() == naja::DNL::DNLID_MAX) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }

  const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(inputTerm.getIsoID());
  if (iso.isConstant() || iso.getDrivers().size() != 1) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }

  return iso.getDrivers().front();
}

std::optional<naja::DNL::DNLID> getClockTreeBufferSourceDriverTerm(
    naja::DNL::DNLFull* dnl,
    const naja::DNL::DNLTerminalFull& outputTerm) {
  if (dnl == nullptr || outputTerm.isNull()) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }

  const auto& instance = outputTerm.getDNLInstance();
  std::vector<naja::DNL::DNLID> sourceDrivers;
  auto addInputDriver = [&](const naja::NL::SNLBitTerm* inputBitTerm) {
    if (inputBitTerm == nullptr ||
        inputBitTerm->getDirection() == naja::NL::SNLBitTerm::Direction::Output) {
      return;
    }
    if (const auto driver = getSingleInputDriverTerm(dnl, instance, inputBitTerm)) {
      sourceDrivers.push_back(*driver);
    }
  };

  for (auto* inputBitTerm :
       naja::NL::SNLDesignModeling::getCombinatorialInputs(
           const_cast<naja::NL::SNLBitTerm*>(outputTerm.getSnlBitTerm()))) {
    addInputDriver(inputBitTerm);
  }

  // LCOV_EXCL_START
  if (sourceDrivers.empty()) {
  // LCOV_EXCL_STOP
    if (const auto* model = instance.getSNLModel(); model != nullptr) {
      for (auto* bitTerm : model->getBitTerms()) {
        addInputDriver(bitTerm);
      }
    }
  }

  std::sort(sourceDrivers.begin(), sourceDrivers.end());
  sourceDrivers.erase(
      std::unique(sourceDrivers.begin(), sourceDrivers.end()), sourceDrivers.end());
  if (sourceDrivers.size() != 1) {
    return std::nullopt;
  }
  return sourceDrivers.front();
}

std::unordered_set<size_t> collectTopClockCarrierVarIDs(
    // LCOV_EXCL_START
    const SequentialDesignModel& model) {
    // LCOV_EXCL_STOP
  std::unordered_set<size_t> varIDs;
  for (const auto& key : model.topInputKeys) {
    const auto displayIt = model.displayNameByKey.find(key);
    const auto varIt = model.inputVarByKey.find(key);
    if (displayIt == model.displayNameByKey.end() ||
        varIt == model.inputVarByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (isTopClockCarrierName(displayIt->second) &&
        std::find(model.latchEnableInputs.begin(),
                  model.latchEnableInputs.end(),
                  displayIt->second) == model.latchEnableInputs.end()) {
      varIDs.insert(varIt->second);
    }
  }
  return varIDs;
}

void seedTopClockCarrierEvents(
    const SequentialDesignModel& model,
    const std::unordered_set<size_t>& clockCarrierVarIDs,
    const std::unordered_set<size_t>& structuralTopClockVarIDs,
    std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID) {
  for (const auto& key : model.topInputKeys) {
    const auto displayIt = model.displayNameByKey.find(key);
    const auto varIt = model.inputVarByKey.find(key);
    if (displayIt == model.displayNameByKey.end() ||
        varIt == model.inputVarByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    const bool isTopClock =
        isTopClockCarrierName(displayIt->second) ||
        structuralTopClockVarIDs.find(varIt->second) !=
            structuralTopClockVarIDs.end();
    if (!isTopClock ||
        clockCarrierVarIDs.find(varIt->second) == clockCarrierVarIDs.end()) {
      continue;
    }

    ClockEvent event;
    event.domain = key;
    event.phase = ClockPhase::Pos;
    event.enable = nullptr;
    clockEventByCarrierVarID.emplace(varIt->second, event);
  // LCOV_EXCL_START
  }
}


// LCOV_EXCL_STOP

std::optional<ClockEvent> classifyPendingClockEvent(
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID) {
  BoolExpr* clockExpr =
      buildPendingClockExpr(pending, termDNLID2varID, outputExprByTerm);
  if (clockExpr == nullptr) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }
  return classifyClockEventExpression(clockExpr, clockEventByCarrierVarID);
}

std::vector<ClockCarrierClass> buildClockCarrierClasses(
    const std::vector<size_t>& clockCarrierVarIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID) {
  std::vector<ClockCarrierClass> classes;
  // LCOV_EXCL_START
  classes.reserve(clockEventByCarrierVarID.size());
  for (const auto varID : clockCarrierVarIDs) {
  // LCOV_EXCL_STOP
    const auto eventIt = clockEventByCarrierVarID.find(varID);
    if (eventIt == clockEventByCarrierVarID.end()) {
      continue;
    }
    classes.push_back(
        ClockCarrierClass{varID, eventIt->second.domain, eventIt->second.phase});
  }
  return classes;
}

// LCOV_EXCL_START


// LCOV_EXCL_STOP
size_t expandClockCarrierVarIDsFromBoundaryNames(
    const SequentialDesignModel& model,
    std::unordered_set<size_t>& clockCarrierVarIDs) {
  size_t added = 0;
  for (const auto& [key, varID] : model.inputVarByKey) {
    if (varID < 2 || clockCarrierVarIDs.find(varID) != clockCarrierVarIDs.end()) {
      continue;
    }
    const auto displayIt = model.displayNameByKey.find(key);
    if (displayIt == model.displayNameByKey.end() ||
        // LCOV_EXCL_START
        !isClockTreeCarrierBoundaryName(displayIt->second)) {
        // LCOV_EXCL_STOP
      continue;
    }
    clockCarrierVarIDs.insert(varID);  // LCOV_EXCL_LINE
    ++added;  // LCOV_EXCL_LINE
  }
  return added;
}

size_t expandClockCarrierVarIDsFromTermNames(
    naja::DNL::DNLFull* dnl,
    const std::vector<size_t>& termDNLID2varID,
    std::unordered_set<size_t>& clockCarrierVarIDs,
    const LeafBoundary* boundary) {
  if (dnl == nullptr) {
    return 0;  // LCOV_EXCL_LINE
  }
  size_t added = 0;
  const size_t termCount = std::min(termDNLID2varID.size(), dnl->getNBterms());
  for (naja::DNL::DNLID termID = 0; termID < termCount; ++termID) {
    const size_t varID = termDNLID2varID[termID];
    if (varID < 2 || clockCarrierVarIDs.find(varID) != clockCarrierVarIDs.end()) {
      continue;
    }
    const auto& term = dnl->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (boundary && boundary->containsInstance(term.getDNLInstance().getID())) {
      continue;
    }
    // Model names such as sky130_fd_sc_hs__clkbuf_* are also used as ordinary
    // data buffers after routing.  Name-only promotion is therefore limited to
    // routed branches whose terminal/path/instance name marks them as clock
    // tree; library-cell clkbufs are handled by the structural pass below only
    // when their source actually traces back to a top clock.
    bool isClockCarrier = isClockTreeCarrierTerminalName(term);
    if (!isClockCarrier) {
      continue;
    }
    clockCarrierVarIDs.insert(varID);
    ++added;
  }
  return added;
}

size_t expandClockCarrierVarIDsFromMaterializedTerms(
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    // LCOV_EXCL_START
    std::unordered_set<size_t>& clockCarrierVarIDs,
    std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID) {
    // LCOV_EXCL_STOP
  size_t added = 0;
  bool changed = true;
  while (changed) {
    changed = false;
    for (const auto& [termID, expr] : outputExprByTerm) {
      // LCOV_EXCL_START
      if (termID >= termDNLID2varID.size() || expr == nullptr) {
      // LCOV_EXCL_STOP
        continue;  // LCOV_EXCL_LINE
      }
      const size_t varID = termDNLID2varID[termID];
      if (varID < 2 || clockEventByCarrierVarID.find(varID) !=
                          clockEventByCarrierVarID.end()) {
        continue;
      }

      const auto event =
          classifyClockEventExpression(expr, clockEventByCarrierVarID);
      if (!event.has_value() || !clockEventIsUngated(*event)) {
        continue;
      }

      // This is a phase-preserving clock-tree buffer/inverter inside one
      // extracted design. Gated clocks remain local enable logic, not carriers.
      // LCOV_EXCL_START
      if (clockCarrierVarIDs.insert(varID).second) {
        ++added;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }  // LCOV_EXCL_LINE
      clockEventByCarrierVarID.emplace(varID, *event);
      changed = true;
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP
  }
  return added;
}  // LCOV_EXCL_LINE

size_t expandClockCarrierVarIDsFromPureClockTermExprs(
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    std::unordered_set<size_t>& clockCarrierVarIDs) {
  // LCOV_EXCL_START
  size_t added = 0;
  // LCOV_EXCL_STOP
  for (const auto termID : pureClockCarrierTermIDs) {
    const auto exprIt = outputExprByTerm.find(termID);
    if (exprIt == outputExprByTerm.end() || exprIt->second == nullptr) {
      continue;
    }
    // A structurally pure clock terminal can be represented by a temporary
    // builder variable rather than a published SEC input.  Mark that support as
    // carrier-only too, otherwise it leaks into state transitions as data.
    for (const auto varID : exprIt->second->getSupportVars()) {
      if (varID >= 2 && clockCarrierVarIDs.insert(varID).second) {
        // LCOV_EXCL_START
        ++added;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }  // LCOV_EXCL_LINE
    }
  }
  return added;
}  // LCOV_EXCL_LINE

class PureClockCarrierStructureIndex {
 public:
  explicit PureClockCarrierStructureIndex(
      naja::DNL::DNLFull* dnl,
      const LeafBoundary* boundary,
      const std::vector<std::string>& clockInputs)
      : dnl_(dnl), boundary_(boundary), clockInputs_(clockInputs),
        pureClockMemoStrict_(dnl == nullptr ? 0 : dnl->getNBterms(), -1),
        pureClockMemoAfterNamedClockTree_(
            dnl == nullptr ? 0 : dnl->getNBterms(), -1) {
    for (naja::DNL::DNLID termID = 0;
         termID < pureClockMemoStrict_.size();
         ++termID) {
      if (isPureClockCarrier(termID, false)) {
        pureClockCarrierTermIDs_.push_back(termID);
      }
    }
  }

  const std::vector<naja::DNL::DNLID>& pureClockCarrierTermIDs() const {
    return pureClockCarrierTermIDs_;
  }

  bool contains(naja::DNL::DNLID termID) const {
    return termID < pureClockMemoStrict_.size() &&
           pureClockMemoStrict_[termID] == 1;
  }

  const std::vector<std::string>& edgeClockInputs() const {
    return edgeClockInputs_;
  }

  const std::vector<std::string>& latchEnableInputs() const {
    return latchEnableInputs_;
  }

  // Input variables of the top ports that are pure clock carriers. These are
  // top clocks whatever their name, found by their fanout structure.
  std::unordered_set<size_t> topClockVarIDs(
      const SequentialDesignModel& model) const {
    std::unordered_set<size_t> varIDs;
    for (const auto termID : pureClockCarrierTermIDs_) {
      const auto& term = dnl_->getDNLTerminalFromID(termID);
      if (term.isNull() || !term.isTopPort()) {
        continue;
      }
      const auto varIt = model.inputVarByKey.find(getTerminalPathKey(term));
      if (varIt != model.inputVarByKey.end() && varIt->second >= 2) {
        varIDs.insert(varIt->second);
      }
    }
    return varIDs;
  }

  size_t addMappedCarrierVarIDs(
      const SequentialDesignModel& model,
      const std::vector<size_t>& termDNLID2varID,
      std::unordered_set<size_t>& clockCarrierVarIDs) const {
    size_t added = 0;
    for (const auto termID : pureClockCarrierTermIDs_) {
      if (termID < termDNLID2varID.size()) {
        addCarrierVarID(
            termDNLID2varID[termID], clockCarrierVarIDs, added);
      }

      const auto& term = dnl_->getDNLTerminalFromID(termID);
      if (term.isNull()) {
        continue;  // LCOV_EXCL_LINE
      }
      const auto varIt = model.inputVarByKey.find(getTerminalPathKey(term));
      if (varIt != model.inputVarByKey.end()) {
        addCarrierVarID(varIt->second, clockCarrierVarIDs, added);
      }
    }
    return added;
  }

 private:
  static void addCarrierVarID(
      size_t varID,
      std::unordered_set<size_t>& clockCarrierVarIDs,
      size_t& added) {
    if (varID >= 2 && clockCarrierVarIDs.insert(varID).second) {
      ++added;
    }
  }

  bool isPureClockCarrier(
      naja::DNL::DNLID termID,
      bool afterNamedClockTree) {
    if (termID == naja::DNL::DNLID_MAX ||
        termID >= pureClockMemoStrict_.size()) {
      return false;  // LCOV_EXCL_LINE
    }
    int8_t& cached = afterNamedClockTree
                         ? pureClockMemoAfterNamedClockTree_[termID]
                         : pureClockMemoStrict_[termID];
    if (cached != -1) {
      return cached == 1;
    }
    cached = 0;

    const auto& term = dnl_->getDNLTerminalFromID(termID);
    if (term.isNull()) {
      return false;  // LCOV_EXCL_LINE
    }
    if (boundary_ && boundary_->containsInstance(term.getDNLInstance().getID())) {
      return false;
    }

    if (term.isTopPort() &&
        term.getSnlBitTerm()->getDirection() !=
            naja::NL::SNLBitTerm::Direction::Output) {
      // A top input is a clock when its fanout reaches only sequential clock
      // pins, through combinational cells. The name is only a fallback.
      const bool structural = drivesOnlySequentialClockPins(termID);
      if (!structural && std::getenv("KEPLER_SEC_DIAG") != nullptr &&
          !clockOnlyFailure_.empty()) {
        std::fprintf(stderr, "SEC diag: top input %s is not clock-only: %s\n",
                     getTerminalDisplayName(term).c_str(),
                     clockOnlyFailure_.c_str());
        clockOnlyFailure_.clear();
      }
      const std::string name = getTerminalDisplayName(term);
      bool result = structural || isTopClockCarrierName(name);
      if (result) {
        const ClockUse use = clockUse(termID);
        if (use == ClockUse::Edge) {
          edgeClockInputs_.push_back(name);
        } else if (use == ClockUse::LatchEnable &&
                   std::find(clockInputs_.begin(), clockInputs_.end(), name) ==
                       clockInputs_.end()) {
          latchEnableInputs_.push_back(name);
          result = false;
        }
      }
      cached = result ? 1 : 0;
      return result;
    }

    if (term.getSnlBitTerm()->getDirection() !=
        naja::NL::SNLBitTerm::Direction::Output) {
      const auto isoID = term.getIsoID();
      if (isoID == naja::DNL::DNLID_MAX) {
        return false;  // LCOV_EXCL_LINE
      }
      const auto& iso = dnl_->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      if (iso.isConstant() || iso.getDrivers().size() != 1) {
        return false;
      }
      const bool result = isPureClockCarrier(
          iso.getDrivers().front(), afterNamedClockTree);
      cached = result ? 1 : 0;
      return result;
    }

    if (term.isTopPort()) {
      return false;
    }

    if (isPotentialClockTreeBufferCell(term)) {
      const auto sourceDriver =
          getClockTreeBufferSourceDriverTerm(dnl_, term);
      const bool result = sourceDriver.has_value() &&
                          isPureClockCarrier(*sourceDriver, true);
      cached = result ? 1 : 0;
      return result;
    }

    if (afterNamedClockTree) {
      // Some CTS flows insert a generic root buffer before the named clkbuf
      // tree. Once a named clock-tree branch has been seen, permit transparent
      // single-input cells to bridge that root back to the top clock.
      const auto sourceDriver =
          getClockTreeBufferSourceDriverTerm(dnl_, term);
      const bool result = sourceDriver.has_value() &&
                          isPureClockCarrier(*sourceDriver, true);
      cached = result ? 1 : 0;
      return result;
    }

    return false;
  }

  // Number of sequential clock pins reached from the term's iso when every
  // reader is a sequential clock pin, an input of a combinational cell whose
  // dependent outputs are clock-only in turn, or an inert sink (a pin without
  // function such as an antenna diode, or a cell whose outputs drive nothing,
  // such as a clock load). -1 when a reader is a data pin or a top output.
  // A top input is a clock when this is positive.
  bool drivesOnlySequentialClockPins(naja::DNL::DNLID termID) {
    return clockPinsReached(termID) > 0;
  }

  int clockPinsReached(naja::DNL::DNLID termID) {
    const auto memoIt = clockOnlyFanoutMemo_.find(termID);
    if (memoIt != clockOnlyFanoutMemo_.end()) {
      return memoIt->second == kInProgress ? -1 : memoIt->second;
    }
    clockOnlyFanoutMemo_[termID] = kInProgress;  // a loop is not a clock
    int reached = 0;
    const auto& term = dnl_->getDNLTerminalFromID(termID);
    const auto isoID = term.isNull() ? naja::DNL::DNLID_MAX : term.getIsoID();
    if (isoID != naja::DNL::DNLID_MAX) {
      const auto& iso = dnl_->getDNLIsoDB().getIsoFromIsoIDconst(isoID);
      for (const auto readerID : iso.getReaders()) {
        const int readerClockPins = clockPinsThroughReader(readerID);
        if (readerClockPins < 0) {
          reached = -1;
          break;
        }
        reached += readerClockPins;
      }
    }
    clockOnlyFanoutMemo_[termID] = reached;
    return reached;
  }

  int clockPinsThroughReader(naja::DNL::DNLID readerID) {
    const auto& reader = dnl_->getDNLTerminalFromID(readerID);
    if (reader.isNull() || reader.isTopPort()) {
      noteClockOnlyFailure("reader is a top port");
      return -1;
    }
    const auto& instance = reader.getDNLInstance();
    const auto* model = instance.getSNLModel();
    if (model != nullptr && naja::NL::NLDB0::isFormalProperty(model)) {
      return 0;  // a property only observes: the clock it names stays a clock
    }
    if (boundary_ && boundary_->containsInstance(instance.getID())) {
      noteClockOnlyFailure("reader inside boundary");
      return -1;
    }
    auto* bitTerm = const_cast<naja::NL::SNLBitTerm*>(reader.getSnlBitTerm());
    if (model == nullptr || bitTerm == nullptr) {
      noteClockOnlyFailure("reader without model");
      return -1;
    }
    const auto describe = [&]() {
      return instance.getFullPath() + "/" + bitTerm->getName().getString() +
             " (" + model->getName().getString() + ")";
    };
    if (naja::NL::SNLDesignModeling::hasSequentialModel(model)) {
      const auto& sequential =
          naja::NL::SNLDesignModeling::getSequentialModel(
              instance.getSNLInstance());
      using Operator =
          naja::NL::SNLDesignModeling::BooleanExpression::Operator;
      for (const auto& node : sequential.clockedOn.nodes) {
        if (node.operation == Operator::Term && node.term == bitTerm) {
          return 1;
        }
      }
      noteClockOnlyFailure("sequential non-clock pin " + describe());
      return -1;
    }
    int reached = 0;
    for (auto* outputBitTerm :
         naja::NL::SNLDesignModeling::getCombinatorialOutputs(bitTerm)) {
      const auto& outputTerm = instance.getTerminalFromBitTerm(outputBitTerm);
      if (outputTerm.isNull()) {
        continue;
      }
      const int outputClockPins = clockPinsReached(outputTerm.getID());
      if (outputClockPins < 0) {
        noteClockOnlyFailure("combinational output not clock-only after " +
                             describe());
        return -1;
      }
      reached += outputClockPins;
    }
    return reached;  // a pin without function or without loads is inert
  }

  // How the design uses a term, through combinational cells. A latch follows
  // its data at the level of its enable, whenever the enable or the data
  // changes, while a register reads an edge of its clock (IEEE 1800-2017,
  // 9.2.2.2.1, 9.2.2.3 and 9.2.2.4): an input that only opens latches is a
  // condition like any other and gives no phase to read them by. A cell
  // without a model may read an edge.
  enum class ClockUse { None, LatchEnable, Edge };

  ClockUse clockUse(naja::DNL::DNLID termID) {
    using Modeling = naja::NL::SNLDesignModeling;
    bool opensLatch = false;
    std::vector<naja::DNL::DNLID> work{termID};
    std::unordered_set<naja::DNL::DNLID> seen{termID};
    while (!work.empty()) {
      const auto isoID = dnl_->getDNLTerminalFromID(work.back()).getIsoID();
      work.pop_back();
      if (isoID == naja::DNL::DNLID_MAX) {
        continue;
      }
      for (const auto readerID :
           dnl_->getDNLIsoDB().getIsoFromIsoIDconst(isoID).getReaders()) {
        const auto& reader = dnl_->getDNLTerminalFromID(readerID);
        if (reader.isNull() || reader.isTopPort()) {
          continue;
        }
        const auto& instance = reader.getDNLInstance();
        auto* bitTerm = const_cast<naja::NL::SNLBitTerm*>(reader.getSnlBitTerm());
        const auto* model = instance.getSNLModel();
        if (model != nullptr && naja::NL::NLDB0::isFormalProperty(model)) {
          continue;  // the caller names the clocks of the properties
        }
        if (model == nullptr || bitTerm == nullptr ||
            (boundary_ && boundary_->containsInstance(instance.getID()))) {
          return ClockUse::Edge;
        }
        if (Modeling::hasSequentialModel(model)) {
          const auto& sequential =
              Modeling::getSequentialModel(instance.getSNLInstance());
          const auto& nodes = sequential.clockedOn.nodes;
          if (std::any_of(nodes.begin(), nodes.end(), [&](const auto& node) {
                return node.operation ==
                           Modeling::BooleanExpression::Operator::Term &&
                       node.term == bitTerm;
              })) {
            if (sequential.kind != Modeling::SequentialModel::Kind::Latch) {
              return ClockUse::Edge;
            }
            opensLatch = true;
          }
          continue;
        }
        if (!Modeling::getClockRelatedInputs(bitTerm).empty() ||
            !Modeling::getClockRelatedOutputs(bitTerm).empty() ||
            isMemoryClock(instance.getSNLInstance(), bitTerm)) {
          return ClockUse::Edge;
        }
        for (auto* output : Modeling::getCombinatorialOutputs(bitTerm)) {
          const auto& outputTerm = instance.getTerminalFromBitTerm(output);
          if (!outputTerm.isNull() && seen.insert(outputTerm.getID()).second) {
            work.push_back(outputTerm.getID());
          }
        }
      }
    }
    return opensLatch ? ClockUse::LatchEnable : ClockUse::None;
  }

  static bool isMemoryClock(const naja::NL::SNLInstance* instance,
                            const naja::NL::SNLBitTerm* term) {
    using Modeling = naja::NL::SNLDesignModeling;
    if (!Modeling::hasMemoryInterface(instance->getModel())) {
      return false;
    }
    const auto& interface = Modeling::getMemoryInterface(instance);
    const auto onTerm = [&](const auto& port) { return port.clock == term; };
    return interface.clock == term ||
           std::any_of(interface.writePorts.begin(), interface.writePorts.end(),
                       onTerm) ||
           std::any_of(interface.readPorts.begin(), interface.readPorts.end(),
                       onTerm);
  }

  void noteClockOnlyFailure(const std::string& reason) {
    if (clockOnlyFailure_.empty()) {
      clockOnlyFailure_ = reason;
    }
  }

  static constexpr int kInProgress = -2;

  naja::DNL::DNLFull* dnl_ = nullptr;
  const LeafBoundary* boundary_ = nullptr;
  const std::vector<std::string>& clockInputs_;
  std::vector<std::string> edgeClockInputs_;
  std::vector<std::string> latchEnableInputs_;
  std::vector<int8_t> pureClockMemoStrict_;
  std::vector<int8_t> pureClockMemoAfterNamedClockTree_;
  std::vector<naja::DNL::DNLID> pureClockCarrierTermIDs_;
  std::unordered_map<naja::DNL::DNLID, int> clockOnlyFanoutMemo_;
  std::string clockOnlyFailure_;
};


struct ExtractContext {
  naja::NL::SNLDesign* top = nullptr;
  naja::NL::NLUniverse* universe = nullptr;
  naja::NL::SNLDesign* previousTop = nullptr;
  std::string topName;
  bool secDiagEnabled = false;
  // LCOV_EXCL_START
  KEPLER_FORMAL::BuildPrimaryOutputClauses builder;
  // LCOV_EXCL_STOP
  decltype(naja::DNL::get()) dnl = nullptr;
  const LeafBoundary* boundary = nullptr;
  std::vector<std::string> clockInputs;
  std::unordered_map<naja::DNL::DNLID, SignalKey> inputKeyByTerm;
  std::unordered_map<naja::DNL::DNLID, SignalKey> topOutputKeyByTerm;
  // LCOV_EXCL_START
  std::set<SignalKey, SignalKeyLess> topInputKeys;
  std::set<SignalKey, SignalKeyLess> topOutputKeys;
  std::set<SignalKey, SignalKeyLess> environmentInputs;
  std::set<SignalKey, SignalKeyLess> stateBits;
  // LCOV_EXCL_STOP
  std::set<SignalKey, SignalKeyLess> allObservedOutputs;
  // LCOV_EXCL_START
  std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>
      collectedSkippedOutputs;
  bool clockLevels = false;
  bool hasOpaqueInternalTerminals = false;
  std::unordered_set<naja::DNL::DNLID> opaqueSkippedTopOutputTerms;
  std::unique_ptr<PureClockCarrierStructureIndex> pureClockCarrierStructure;
  std::vector<PendingTransition> pendingTransitions;
  std::vector<PendingMemoryInstance> pendingMemoryInstances;
};

std::string describeSupportVarOrigins(  // LCOV_EXCL_LINE
    const ExtractContext& ctx,
    // LCOV_EXCL_STOP
    size_t varID,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs) {
  std::ostringstream out;  // LCOV_EXCL_LINE
  bool first = true;  // LCOV_EXCL_LINE
  const size_t termCount = std::min(termDNLID2varID.size(), ctx.dnl->getNBterms());  // LCOV_EXCL_LINE
  for (naja::DNL::DNLID termID = 0; termID < termCount; ++termID) {  // LCOV_EXCL_LINE
    if (termDNLID2varID[termID] != varID) {  // LCOV_EXCL_LINE
      continue;  // LCOV_EXCL_LINE
    }
    if (!first) {  // LCOV_EXCL_LINE
      out << ", ";  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    first = false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    const auto& term = ctx.dnl->getDNLTerminalFromID(termID);  // LCOV_EXCL_LINE
    out << "term#" << termID << ":" << getTerminalDisplayName(term);  // LCOV_EXCL_LINE
    out << ":input_key=" << (ctx.inputKeyByTerm.find(termID) != ctx.inputKeyByTerm.end());  // LCOV_EXCL_LINE
    out << ":pure_clock=" << (pureClockCarrierTermIDs.find(termID) !=  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
                               pureClockCarrierTermIDs.end());  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  // LCOV_EXCL_START
  if (first) {  // LCOV_EXCL_LINE
    out << "no direct term";  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  return out.str();  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
}  // LCOV_EXCL_LINE

// LCOV_EXCL_START


// LCOV_EXCL_STOP
void logUnpublishedTransitionSupport(
    // LCOV_EXCL_START
    const ExtractContext& ctx,
    const SequentialDesignModel& model,
    const PendingTransition& pending,
    BoolExpr* nextStateExpr,
    const std::vector<size_t>& termDNLID2varID,
    // LCOV_EXCL_STOP
    const std::unordered_set<size_t>& clockCarrierVarIDs,
    // LCOV_EXCL_START
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs) {
  if (nextStateExpr == nullptr ||
      std::getenv("KEPLER_SEC_CLOCK_GATE_DIAG") == nullptr) {
    return;
  }


// LCOV_EXCL_STOP
  std::unordered_set<size_t> publishedVars;  // LCOV_EXCL_LINE
  publishedVars.reserve(model.inputVarByKey.size());  // LCOV_EXCL_LINE
  for (const auto& [_, varID] : model.inputVarByKey) {  // LCOV_EXCL_LINE
    publishedVars.insert(varID);  // LCOV_EXCL_LINE
  }

  for (const auto varID : nextStateExpr->getSupportVars()) {  // LCOV_EXCL_LINE
    if (varID < 2 || publishedVars.find(varID) != publishedVars.end() ||  // LCOV_EXCL_LINE
        clockCarrierVarIDs.find(varID) != clockCarrierVarIDs.end()) {  // LCOV_EXCL_LINE
      continue;  // LCOV_EXCL_LINE
    }
    const auto displayIt = model.displayNameByKey.find(pending.stateKey);  // LCOV_EXCL_LINE
    const std::string stateName =
        displayIt == model.displayNameByKey.end()  // LCOV_EXCL_LINE
            ? signalKeyToString(pending.stateKey)  // LCOV_EXCL_LINE
            : displayIt->second;  // LCOV_EXCL_LINE
    std::fprintf(  // LCOV_EXCL_LINE
        stderr,  // LCOV_EXCL_LINE
        "SEC diag: transition `%s` unpublished support v%zu origins=[%s]\n",
        stateName.c_str(),  // LCOV_EXCL_LINE
        varID,  // LCOV_EXCL_LINE
        describeSupportVarOrigins(  // LCOV_EXCL_LINE
            ctx, varID, termDNLID2varID, pureClockCarrierTermIDs).c_str());  // LCOV_EXCL_LINE
  }  // LCOV_EXCL_LINE
  std::fflush(stderr);  // LCOV_EXCL_LINE
}

void collectInitialBuilderBoundary(ExtractContext& ctx) {
  KEPLER_FORMAL::destroyDnl();
  ctx.universe->setTopDesign(ctx.top);

  // Reuse the existing miter frontend to discover the relevant boundary
  // signals before we ask it to build Boolean formulas.
  if (ctx.secDiagEnabled) {
    fprintf(stderr, "SEC diag: extract(%s) collect begin\n", ctx.topName.c_str());
    fflush(stderr);
  }
  ctx.builder.collect();
  ctx.collectedSkippedOutputs = ctx.builder.getSkippedOutputs();
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) collect end inputs=%zu outputs=%zu\n",
        ctx.topName.c_str(),
        ctx.builder.getInputs().size(),
        ctx.builder.getOutputs().size());
    fflush(stderr);
  }

  ctx.dnl = naja::DNL::get();
  ctx.boundary = ctx.builder.getLeafBoundary();
}

SignalKey boundaryPortKey(const BoundaryPort& port) {
  return {{uint64_t{1} << 62, static_cast<uint64_t>(port.pairIndex),
           static_cast<uint64_t>(naja::NL::NLName(port.pinName).getID())},
          {static_cast<naja::NL::NLID::DesignObjectID>(port.bit)}};
}

void collectTopInterfaceTerms(ExtractContext& ctx, SequentialDesignModel& model) {
  const auto topInstance = ctx.dnl->getTop();
  for (naja::DNL::DNLID termID = topInstance.getTermIndexes().first;
       termID != naja::DNL::DNLID_MAX && termID <= topInstance.getTermIndexes().second;
       ++termID) {
    const auto& term = ctx.dnl->getDNLTerminalFromID(termID);
    SignalKey key = getTerminalPathKey(term);
    model.displayNameByKey.try_emplace(key, getTerminalDisplayName(term));
    if (term.getSnlBitTerm()->getDirection() ==
        naja::NL::SNLBitTerm::Direction::Input) {
      ctx.topInputKeys.insert(key);
      continue;
    }
    if (BuildPrimaryOutputClauses::isIgnoredUnconnectedTopPort(termID)) {
      continue;
    }
    ctx.topOutputKeys.insert(key);
    ctx.topOutputKeyByTerm.emplace(termID, key);
    ctx.allObservedOutputs.insert(key);
  }
  if (ctx.boundary) {
    for (const auto termID : ctx.boundary->getOutputs()) {
      const auto& port = *ctx.boundary->getPort(termID);
      const auto key = boundaryPortKey(port);
      model.displayNameByKey.emplace(key, port.topTermName + "[0]");
      ctx.topOutputKeys.insert(key);
      ctx.topOutputKeyByTerm.emplace(termID, key);
      ctx.allObservedOutputs.insert(key);
    }
    for (const auto termID : ctx.boundary->getInputs()) {
      ctx.topInputKeys.insert(boundaryPortKey(*ctx.boundary->getPort(termID)));
    }
  }
}

void filterOpaqueBuilderInputs(
    ExtractContext& ctx,
    const SequentialDesignModel& model) {
  std::vector<naja::DNL::DNLID> retainedInputs;
  retainedInputs.reserve(ctx.builder.getInputs().size());
  for (const auto termID : ctx.builder.getInputs()) {
    const auto keyIt = ctx.inputKeyByTerm.find(termID);
    const auto skipIt = keyIt == ctx.inputKeyByTerm.end()
                            ? model.connectivitySkipInfoByKey.end()
                            : model.connectivitySkipInfoByKey.find(keyIt->second);
    const bool opaque =
        skipIt != model.connectivitySkipInfoByKey.end() &&
        skipIt->second.origin == ConnectivitySkipOrigin::OpaqueInternal;
    if (!opaque) {
      retainedInputs.push_back(termID);
    }
  }
  ctx.builder.setInputs(retainedInputs);
}

void skipTopOutputsReachedByOpaqueTerminals(
    ExtractContext& ctx,
    SequentialDesignModel& model) {
  if (ctx.boundary) {
    // The fanout precheck follows cell arcs across selected leaves. Let the
    // PI/PO clouds report opaque dependencies while stopping at those leaves.
    ctx.hasOpaqueInternalTerminals = std::any_of(
        model.connectivitySkipInfoByKey.begin(), model.connectivitySkipInfoByKey.end(),
        [](const auto& item) {
          return item.second.origin == ConnectivitySkipOrigin::OpaqueInternal;
        });
    return;
  }
  std::vector<OpaqueTerminalSeed> opaqueSeeds;
  for (const auto leafID : ctx.dnl->getLeaves()) {
    const auto& instance = ctx.dnl->getDNLInstanceFromID(leafID);
    for (naja::DNL::DNLID termID = instance.getTermIndexes().first;
         termID != naja::DNL::DNLID_MAX &&
         termID <= instance.getTermIndexes().second;
         ++termID) {
      const auto& term = ctx.dnl->getDNLTerminalFromID(termID);
      if (term.isNull() ||
          term.getSnlBitTerm()->getDirection() ==
              naja::NL::SNLBitTerm::Direction::Input) {
        continue;
      }
      const auto skipIt =
          model.connectivitySkipInfoByKey.find(getTerminalPathKey(term));
      if (skipIt != model.connectivitySkipInfoByKey.end() &&
          skipIt->second.origin == ConnectivitySkipOrigin::OpaqueInternal) {
        opaqueSeeds.push_back({termID, skipIt->second.detail});
      }
    }
  }

  ctx.hasOpaqueInternalTerminals = !opaqueSeeds.empty();
  const SecNetlistChecks checks(ctx.dnl);
  const auto reachedOutputs = checks.findTopOutputsReachedByOpaqueTerminals(
      std::move(opaqueSeeds));
  for (const auto& reached : reachedOutputs) {
    const auto outputIt =
        ctx.topOutputKeyByTerm.find(reached.topOutputTermID);
    if (outputIt == ctx.topOutputKeyByTerm.end()) {
      continue;
    }
    ctx.opaqueSkippedTopOutputTerms.insert(reached.topOutputTermID);
    model.connectivitySkipInfoByKey.insert_or_assign(
        outputIt->second,
        makeOpaqueInternalSkip(reached.source.detail));
  }
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) opaque_reached_outputs=%zu\n",
        ctx.topName.c_str(),
        ctx.opaqueSkippedTopOutputTerms.size());
    fflush(stderr);
  }
}

void classifyBuilderBoundaryTerms(ExtractContext& ctx, SequentialDesignModel& model) {
  // The miter builder already exposes sequential outputs as "inputs" and
  // sequential next-state pins as "outputs"; we normalize those into SEC's
  // environment/state/output buckets here.
  for (const auto inputTermID : ctx.builder.getInputs()) {
    const auto& term = ctx.dnl->getDNLTerminalFromID(inputTermID);
    if (ctx.boundary && ctx.boundary->isInput(inputTermID)) {
      const auto& port = *ctx.boundary->getPort(inputTermID);
      const auto key = boundaryPortKey(port);
      ctx.inputKeyByTerm.emplace(inputTermID, key);
      model.displayNameByKey.emplace(key, port.topTermName + "[0]");
      ctx.environmentInputs.insert(key);
      continue;
    }
    if (isConstantInternalOutputTerm(term)) {
      continue;
    }
    SignalKey key = getTerminalPathKey(term);
    ctx.inputKeyByTerm.emplace(inputTermID, key);
    model.displayNameByKey.try_emplace(key, getTerminalDisplayName(term));
    if (isSequentialStateOutput(term)) {
      ctx.stateBits.insert(key);
      if (auto netName = getTerminalNetDisplayName(term); !netName.empty()) {
        model.outputNetNameByKey.try_emplace(key, std::move(netName));
        if (const auto* bit = dynamic_cast<const naja::NL::SNLBusNetBit*>(
                term.getSnlTerm()->getNet())) {
          model.outputNetRangeByKey.try_emplace(
              key, bit->getBus()->getMSB(), bit->getBus()->getLSB());
        }
      }
    } else if (term.isTopPort()) {
      ctx.environmentInputs.insert(key);
    } else {
      const auto truthTable = naja::NL::SNLDesignModeling::getTruthTable(
          term.getDNLInstance().getSNLInstance(),
          term.getSnlBitTerm()->getOrderID());
      const std::string reason = truthTable.isInitialized()
          ? "the internal output has no usable SEC model"
          : "no initialized combinational truth table or usable sequential model";
      model.connectivitySkipInfoByKey.insert_or_assign(
          key,
          makeOpaqueInternalSkip(term, reason));
    }
  }
// LCOV_EXCL_START
}
// LCOV_EXCL_STOP

std::optional<SequentialInstanceScan> scanSequentialInstance(
    const naja::DNL::DNLInstanceFull& instance) {
  // LCOV_EXCL_START
  SequentialInstanceScan scan;
  // LCOV_EXCL_STOP
  std::vector<naja::DNL::DNLID> physicalStateOutputTermIDs;

  for (naja::DNL::DNLID termID = instance.getTermIndexes().first;
       termID != naja::DNL::DNLID_MAX &&
       termID <= instance.getTermIndexes().second;
       ++termID) {
    const auto& term = naja::DNL::get()->getDNLTerminalFromID(termID);
    if (!term.isNull()) {
      scan.modelTermIDs.emplace(
          term.getSnlBitTerm(),
          PendingPinTerm{termID, term.getSnlBitTerm()->getBit()});
      if (isSequentialStateOutput(term) &&
          term.getSnlBitTerm()->getDirection() !=
              naja::NL::SNLBitTerm::Direction::Input) {
        physicalStateOutputTermIDs.push_back(termID);
      }
    }
  }

  const auto* primitive = instance.getSNLModel();
  // Resolve the model per instance: a primitive modeled with
  // setSequentialModelFromParameters selects its model from the instance
  // parameters, and the design overload throws for it.
  const naja::NL::SNLDesignModeling::SequentialModel* sequentialModel =
      naja::NL::SNLDesignModeling::hasSequentialModel(primitive)
          ? &naja::NL::SNLDesignModeling::getSequentialModel(
                instance.getSNLInstance())
          : nullptr;
  if (sequentialModel != nullptr &&
      sequentialModel->kind ==
          naja::NL::SNLDesignModeling::SequentialModel::Kind::Latch &&
      !KEPLER_FORMAL::Config::getSecLatchAbstraction()) {
    for (const auto termID : physicalStateOutputTermIDs) {
      scan.opaqueStateOutputs.push_back(
          {termID, "Naja latch sequential models are not supported by SEC"});
    }
  } else if (sequentialModel != nullptr) {
    scan.model = sequentialModel;
    scan.isLatch = sequentialModel->kind ==
                   naja::NL::SNLDesignModeling::SequentialModel::Kind::Latch;
    scan.region =
        naja::NL::NLDB0::getUpdateRegion(instance.getSNLInstance());
    scan.opaqueStateReasons.resize(scan.model->states.size());
    std::unordered_set<naja::DNL::DNLID> modeledPhysicalOutputs;
    for (const auto& output : scan.model->outputs) {
      const auto termIt = scan.modelTermIDs.find(output.term);
      if (termIt == scan.modelTermIDs.end()) {
        continue;
      }
      modeledPhysicalOutputs.insert(termIt->second.termID);
      const auto stateReference = getStateOutputReference(output.function);
      if (!stateReference.has_value() ||
          stateReference->first >= scan.model->states.size()) {
        scan.opaqueStateOutputs.push_back(
            {termIt->second.termID,
             "Unsupported Naja sequential output function"});
        continue;
      }
      scan.stateOutputs.push_back({
          termIt->second.termID,
          termIt->second.bit,
          stateReference->first,
          stateReference->second});
    }
    for (const auto termID : physicalStateOutputTermIDs) {
      if (modeledPhysicalOutputs.find(termID) == modeledPhysicalOutputs.end()) {
        scan.opaqueStateOutputs.push_back(
            {termID, "Missing Naja sequential output model"});
      }
    }

    using Operator =
        naja::NL::SNLDesignModeling::BooleanExpression::Operator;
    std::unordered_set<const naja::NL::SNLBitTerm*> modeledUpdateTerms;
    auto collectTerms = [&](
        const naja::NL::SNLDesignModeling::BooleanExpression& expression) {
      for (const auto& node : expression.nodes) {
        if (node.operation == Operator::Term) {
          modeledUpdateTerms.insert(node.term);
        }
      }
    };
    for (const auto& state : scan.model->states) {
      collectTerms(state.nextState);
      if (state.clear.has_value()) collectTerms(*state.clear);
      if (state.preset.has_value()) collectTerms(*state.preset);
    }
    // Timing arcs are declared once per primitive while a model set with
    // setSequentialModelFromParameters is selected per instance: an input
    // with an input-to-clock arc that the selected model does not read (for
    // example a disabled load enable or reset) is unused by this instance,
    // not an unsupported update pin (keplertech/kepler-formal#280).
    const bool parameterizedModel =
        naja::NL::SNLDesignModeling::hasSequentialModelFromParameters(primitive);
    for (const auto& [modelTerm, _] : scan.modelTermIDs) {
      if (!parameterizedModel &&
          isSequentialNextStateInput(
              instance.getTerminalFromBitTerm(
                  const_cast<naja::NL::SNLBitTerm*>(modelTerm))) &&
          modeledUpdateTerms.find(modelTerm) == modeledUpdateTerms.end()) {
        const std::string reason =
            "Unsupported sequential primitive with update pin `" +
            modelTerm->getName().getString() + "`";
        std::unordered_set<const naja::NL::SNLBitTerm*> relatedClocks;
        for (auto* clock : naja::NL::SNLDesignModeling::getInputRelatedClocks(
                 const_cast<naja::NL::SNLBitTerm*>(modelTerm))) {
          relatedClocks.insert(clock);
        }
        for (const auto& stateOutput : scan.stateOutputs) {
          auto* outputTerm = naja::DNL::get()
                                 ->getDNLTerminalFromID(stateOutput.termID)
                                 .getSnlBitTerm();
          const auto outputClocks =
              naja::NL::SNLDesignModeling::getOutputRelatedClocks(outputTerm);
          if (std::any_of(
                  outputClocks.begin(),
                  outputClocks.end(),
                  [&](const auto* clock) {
                    return relatedClocks.find(clock) != relatedClocks.end();
                  })) {
            scan.opaqueStateReasons[stateOutput.stateIndex] = reason;
          }
        }
      }
    }

    const naja::NL::SNLBitTerm* sharedDataTerm = nullptr;
    bool hasSharedScalarData = scan.model->states.size() > 1;
    for (const auto& state : scan.model->states) {
      if (!state.nextState.isValid()) {
        hasSharedScalarData = false;
        break;
      }
      const auto& root = state.nextState.nodes[state.nextState.root];
      if (root.operation != Operator::Term ||
          (sharedDataTerm != nullptr && root.term != sharedDataTerm)) {
        hasSharedScalarData = false;
        break;
      }
      sharedDataTerm = root.term;
    }
    if (hasSharedScalarData) {
      std::fill(
          scan.opaqueStateReasons.begin(),
          scan.opaqueStateReasons.end(),
          "Shared scalar data input cannot define multiple independent state "
          "outputs");
    }
  } else {
    for (const auto termID : physicalStateOutputTermIDs) {
      scan.opaqueStateOutputs.push_back(
          {termID, naja::NL::SNLDesignModeling::hasMemoryInterface(primitive)
                       ? "A memory is not modelled"
                       : "Missing Naja sequential model"});
    }
  }

  if (scan.stateOutputs.empty() && scan.opaqueStateOutputs.empty()) {
    return std::nullopt;
  }

  return scan;
}

SignalKey makeMemoryCellStateKey(
    const naja::DNL::DNLInstanceFull& instance,
    size_t cellIndex,
    size_t bitIndex) {
  SignalKey key;
  const auto pathNames = instance.getPath().getPathNames();
  key.first.reserve(pathNames.size() + 1);
  for (const auto& name : pathNames) {
    key.first.push_back(name.getID());
  }
  key.first.push_back(naja::NL::NLName("__MEM_CELL").getID());
  key.second.push_back(
      // LCOV_EXCL_START
      static_cast<naja::NL::NLID::DesignObjectID>(cellIndex));
      // LCOV_EXCL_STOP
  key.second.push_back(
      static_cast<naja::NL::NLID::DesignObjectID>(bitIndex));
  return key;
}

std::string makeMemoryCellStateDisplayName(
    const naja::DNL::DNLInstanceFull& instance,
    size_t cellIndex,
    size_t bitIndex) {
  // LCOV_EXCL_START
  std::ostringstream oss;
  // LCOV_EXCL_STOP
  oss << instance.getFullPath() << ".__MEM_CELL[" << cellIndex << "]["
      << bitIndex << "]";
  return oss.str();
}

// LCOV_EXCL_START


// LCOV_EXCL_STOP
std::unordered_map<const naja::NL::SNLBitTerm*, naja::DNL::DNLID>
collectInstanceTermIDByBitTerm(const naja::DNL::DNLInstanceFull& instance) {
  std::unordered_map<const naja::NL::SNLBitTerm*, naja::DNL::DNLID> termIDs;
  for (naja::DNL::DNLID termID = instance.getTermIndexes().first;
       termID != naja::DNL::DNLID_MAX &&
       // LCOV_EXCL_START
       termID <= instance.getTermIndexes().second;
       // LCOV_EXCL_STOP
       ++termID) {
    const auto& term = naja::DNL::get()->getDNLTerminalFromID(termID);
    // LCOV_EXCL_START
    if (term.isNull()) {
    // LCOV_EXCL_STOP
      continue;  // LCOV_EXCL_LINE
    }
    // LCOV_EXCL_START
    termIDs.emplace(term.getSnlBitTerm(), termID);
    // LCOV_EXCL_STOP
  }
  return termIDs;
}

bool supportsStructuredMemoryModel(
    const naja::NL::SNLDesignModeling::MemoryInterface& interface) {
  if (!interface.isValid()) {
    return false;  // LCOV_EXCL_LINE
  }
  // A read-only memory (no write ports) holds no state: its read data is
  // combinational and comes from the primitive truth table.
  if (interface.writePorts.empty()) {
    return false;
  }
  for (const auto& readPort : interface.readPorts) {
    if (readPort.address.size() != interface.abits ||
        readPort.data.size() != interface.width) {
      return false;  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    }
  }
  for (const auto& writePort : interface.writePorts) {
  // LCOV_EXCL_STOP
    if (writePort.address.size() != interface.abits ||
        writePort.data.size() != interface.width) {
      // LCOV_EXCL_START
      return false;  // LCOV_EXCL_LINE
      // LCOV_EXCL_STOP
    }
    if (!writePort.mask.empty() && writePort.mask.size() != interface.width) {
      return false;  // LCOV_EXCL_LINE
    }
    // LCOV_EXCL_START
    if (!writePort.extraWriteInputs.empty()) {
    // LCOV_EXCL_STOP
      return false;  // LCOV_EXCL_LINE
    }
  }
  // LCOV_EXCL_START
  return true;
  // LCOV_EXCL_STOP
}

naja::DNL::DNLID getRequiredInstanceTermID(
    const std::unordered_map<const naja::NL::SNLBitTerm*, naja::DNL::DNLID>&
        termIDsByBitTerm,
    const naja::NL::SNLBitTerm* term,
    const std::string& instancePath,
    const char* context) {
  // LCOV_EXCL_START
  const auto termIt = termIDsByBitTerm.find(term);
  // LCOV_EXCL_STOP
  if (termIt == termIDsByBitTerm.end()) {
    throw std::runtime_error(  // LCOV_EXCL_LINE
        "Missing DNL term for memory " + std::string(context) + " in instance `" +  // LCOV_EXCL_LINE
        // LCOV_EXCL_START
        instancePath + "`");  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
  }
  return termIt->second;
}  // LCOV_EXCL_LINE

bool isNoDriverTerm(naja::DNL::DNLID termID) {
  auto* dnl = naja::DNL::get();
  if (dnl == nullptr || termID == naja::DNL::DNLID_MAX) {
    return true;  // LCOV_EXCL_LINE
  }
  const auto& term = dnl->getDNLTerminalFromID(termID);
  if (term.isNull() || term.getIsoID() == naja::DNL::DNLID_MAX) {
    return true;  // LCOV_EXCL_LINE
  }
  const auto& iso = dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID());
  return !iso.isConstant() && iso.getDrivers().empty();
}

bool isConstantZeroTerm(naja::DNL::DNLID termID) {
  auto* dnl = naja::DNL::get();
  if (dnl == nullptr || termID == naja::DNL::DNLID_MAX) {
    return false;  // LCOV_EXCL_LINE
  }
  const auto& term = dnl->getDNLTerminalFromID(termID);
  if (term.isNull() || term.getIsoID() == naja::DNL::DNLID_MAX) {
    return false;  // LCOV_EXCL_LINE
  }
  return dnl->getDNLIsoDB().getIsoFromIsoIDconst(term.getIsoID()).isConstant0();
}

bool isDisabledMemoryWriteEnable(naja::DNL::DNLID termID) {
  // Some lowered memories expose fixed-width write ports even when a
  // particular port is unused by the RTL. In that shape the enable pin can
  // have a net but no leaf driver; treating it as an active symbolic input
  // would pull unrelated address/data cones into the SEC memory transition.
  // A constant-0 or undriven enable cannot assert in the concrete netlist, so
  // the whole write port is semantically inactive and should be ignored.
  if (isConstantZeroTerm(termID) || isNoDriverTerm(termID)) {
    return true;
  }
  // The same for an enable tied to the unknown or the high-impedance value.
  const auto& iso = naja::DNL::get()->getDNLIsoDB().getIsoFromIsoIDconst(
      naja::DNL::get()->getDNLTerminalFromID(termID).getIsoID());
  return iso.isConstantX() || iso.isConstantZ();
}

// One digit per data bit of a read port, bit 0 first, from a parameter of a
// DB0 memory that holds one word per read port, the word of the last port
// first and each word from its top bit down. `missing` stands for a digit
// that the parameter does not give.
std::string readMemoryReadPortDigits(
    const naja::NL::SNLInstance* instance,
    const char* parameterName,
    size_t portIndex,
    size_t width,
    char missing) {
  std::string digits(width, missing);
  const auto* parameter =
      instance->getInstParameter(naja::NL::NLName(parameterName));
  if (parameter == nullptr) {
    return digits;
  }
  const std::string value = parameter->getValue();
  const auto base = value.find("'b");
  if (base == std::string::npos) {
    return digits;  // LCOV_EXCL_LINE
  }
  const size_t count = value.size() - base - 2;
  for (size_t bit = 0; bit < width; ++bit) {
    const size_t index = portIndex * width + bit;
    if (index < count) {
      digits[bit] = static_cast<char>(std::tolower(
          static_cast<unsigned char>(value[value.size() - 1 - index])));
    }
  }
  return digits;
}

// The binary digits that a parameter of a memory has from bit `first` on, lowest
// first: 0 above its last digit, `absent` if the instance does not set it, and x
// for a digit or a value that is not one.
std::string memoryParameterDigits(const naja::NL::SNLInstance* instance,
                                  const char* parameterName, size_t first, size_t width,
                                  char absent) {
  const auto* parameter = instance->getInstParameter(naja::NL::NLName(parameterName));
  if (parameter == nullptr) {
    return std::string(width, absent);
  }
  const std::string value = parameter->getValue();
  const auto base = value.find("'b");
  std::string digits(width, 'x');
  if (base == std::string::npos || base + 2 == value.size()) {
    return digits;
  }
  const size_t count = value.size() - base - 2;
  const auto digitAt = [&](size_t index) {
    const char digit = value[value.size() - 1 - index];
    return digit == '0' || digit == '1' ? digit : 'x';
  };
  const char above = digitAt(count - 1) == 'x' ? 'x' : '0';
  for (size_t bit = 0; bit < width; ++bit) {
    digits[bit] = first + bit < count ? digitAt(first + bit) : above;
  }
  return digits;
}

void appendPendingMemoryInstance(
    ExtractContext& ctx,
    SequentialDesignModel& model,
    const naja::DNL::DNLInstanceFull& instance) {
  const auto interface =
      naja::NL::SNLDesignModeling::getMemoryInterface(instance.getSNLInstance());
  PendingMemoryInstance pending;
  pending.width = interface.width;
  pending.depth = interface.depth;
  pending.abits = interface.abits;
  pending.resetMode = interface.resetMode;
  pending.asynchronousRead = NLDB0::isMemory(instance.getSNLInstance()->getModel());
  const std::string instancePath = instance.getFullPath();

  for (size_t cellIndex = 0; cellIndex < interface.depth; ++cellIndex) {
    for (size_t bitIndex = 0; bitIndex < interface.width; ++bitIndex) {
      auto key = makeMemoryCellStateKey(instance, cellIndex, bitIndex);
      auto displayName = makeMemoryCellStateDisplayName(instance, cellIndex, bitIndex);
      model.displayNameByKey.try_emplace(key, displayName);
      pending.cellStates.push_back({key, std::move(displayName), cellIndex, bitIndex});
    }
  }
  // A memory with a start image begins with it, as a register does with its
  // start value: word i has the bits of the image from i * width up, which
  // is what the `initial` loop of the primitive assigns, once, at the start
  // (IEEE 1800-2017, 9.2.1). A digit that is x or z leaves its bit without
  // a start value.
  const auto* startImage = instance.getSNLInstance()->getInstParameter(
      naja::NL::NLName("INIT_ENABLE"));
  const size_t memoryBits = interface.depth * interface.width;
  const std::string imageDigits =
      ctx.clockLevels
          ? memoryParameterDigits(instance.getSNLInstance(), "INIT", 0, memoryBits, '0')
          : readMemoryReadPortDigits(instance.getSNLInstance(), "INIT", 0, memoryBits, 'x');
  if (startImage != nullptr && startImage->getValue() == "1") {
    for (const auto& cell : pending.cellStates) {
      const char digit = imageDigits[cell.cellIndex * interface.width + cell.bitIndex];
      if (digit == '0' || digit == '1') {
        model.initialStateValueByKey.emplace(cell.key, digit == '1');
      }
    }
  }

  const auto termIDsByBitTerm = collectInstanceTermIDByBitTerm(instance);
  for (const auto& readPort : interface.readPorts) {
    // A clocked read port of a DB0 memory is modeled as a register: see below.
    const bool modeled = pending.asynchronousRead && readPort.clocked &&
                         termIDsByBitTerm.contains(readPort.clock);
    pending.registeredRead =
        pending.registeredRead ||
        (!modeled && (readPort.clocked || readPort.clock != nullptr ||
                      !readPort.enables.empty() || readPort.reset != nullptr));
  }
  // Modeled memories always expose a reset terminal on the lowered primitive,
  // but SEC should only rebuild that cone when the memory semantics actually
  // use reset. Otherwise a disabled RST pin becomes a fake dependency surface.
  if (pending.resetMode != naja::NL::SNLDesignModeling::MemoryResetMode::None &&
      interface.reset != nullptr) {
    pending.resetTermID = getRequiredInstanceTermID(
        termIDsByBitTerm,
        // LCOV_EXCL_START
        interface.reset,
        instancePath,
        "reset");
        // LCOV_EXCL_STOP
    pending.resetDigits = imageDigits;
  }
  pending.separateWritePorts = interface.clock == nullptr;
  pending.readPorts.reserve(interface.readPorts.size());
  for (size_t portIndex = 0; portIndex < interface.readPorts.size(); ++portIndex) {
    const auto& readPort = interface.readPorts[portIndex];
    PendingMemoryReadPort pendingReadPort;
    pendingReadPort.addressTermIDs.reserve(readPort.address.size());
    pendingReadPort.dataTermIDs.reserve(readPort.data.size());
    size_t bitIndex = 0;
    for (auto* addressTerm : readPort.address) {
      pendingReadPort.addressTermIDs.push_back(
          getRequiredInstanceTermID(
              termIDsByBitTerm,
              addressTerm,
              instancePath,
              "read-address"));
    }
    for (auto* dataTerm : readPort.data) {
      const auto termID = getRequiredInstanceTermID(
          termIDsByBitTerm, dataTerm, instancePath, "read-data");
      pendingReadPort.dataTermIDs.push_back(termID);
      const auto keyIt = ctx.inputKeyByTerm.find(termID);
      if (keyIt == ctx.inputKeyByTerm.end()) {
        throw std::runtime_error(  // LCOV_EXCL_LINE
            "Missing SEC state key for memory read-data bit in instance `" +  // LCOV_EXCL_LINE
            instancePath + "`");  // LCOV_EXCL_LINE
      }
      pending.readOutputs.push_back({keyIt->second, portIndex, bitIndex});
      ++bitIndex;
    }
    if (const auto clockIt = termIDsByBitTerm.find(readPort.clock);
        pending.asynchronousRead && readPort.clocked &&
        clockIt != termIDsByBitTerm.end()) {
      pendingReadPort.clockTermID = clockIt->second;
      for (auto* enableTerm : readPort.enables) {
        pendingReadPort.enableTermIDs.push_back(getRequiredInstanceTermID(
            termIDsByBitTerm, enableTerm, instancePath, "read-enable"));
      }
      pendingReadPort.enableActiveLow = readPort.enableActiveLow;
      if (readPort.resetMode !=
              naja::NL::SNLDesignModeling::MemoryResetMode::None &&
          readPort.reset != nullptr) {
        pendingReadPort.resetTermID = getRequiredInstanceTermID(
            termIDsByBitTerm, readPort.reset, instancePath, "read-reset");
        pendingReadPort.resetMode = readPort.resetMode;
      }
      pendingReadPort.mode = readPort.mode;
      pendingReadPort.resetValues = readMemoryReadPortDigits(
          instance.getSNLInstance(), "RD_RESET_VALUE", portIndex,
          interface.width, '0');
      pendingReadPort.initialValues = readMemoryReadPortDigits(
          instance.getSNLInstance(), "RD_INIT", portIndex, interface.width,
          'x');
      if (ctx.clockLevels) {
        pendingReadPort.resetValues = memoryParameterDigits(
            instance.getSNLInstance(), "RD_RESET_VALUE", portIndex * interface.width,
            interface.width, '0');
      }
    }
    pending.readPorts.push_back(std::move(pendingReadPort));
  }

  pending.writePorts.reserve(interface.writePorts.size());
  for (const auto& writePort : interface.writePorts) {
    std::vector<naja::DNL::DNLID> enableTermIDs;
    enableTermIDs.reserve(writePort.enables.size());
    for (auto* enableTerm : writePort.enables) {
      enableTermIDs.push_back(
          getRequiredInstanceTermID(
              termIDsByBitTerm,
              enableTerm,
              instancePath,
              "write-enable"));
    }
    if (!ctx.clockLevels &&
        std::any_of(
            enableTermIDs.begin(),
            enableTermIDs.end(),
            isDisabledMemoryWriteEnable)) {
      continue;
    }

// LCOV_EXCL_START

    PendingMemoryWritePort pendingWritePort;
    pendingWritePort.addressTermIDs.reserve(writePort.address.size());
    pendingWritePort.dataTermIDs.reserve(writePort.data.size());
    pendingWritePort.maskTermIDs.reserve(writePort.mask.size());
    // LCOV_EXCL_STOP
    pendingWritePort.enableTermIDs = std::move(enableTermIDs);
    // LCOV_EXCL_START
    for (auto* addressTerm : writePort.address) {
      pendingWritePort.addressTermIDs.push_back(
      // LCOV_EXCL_STOP
          getRequiredInstanceTermID(
              termIDsByBitTerm,
              // LCOV_EXCL_START
              addressTerm,
              // LCOV_EXCL_STOP
              instancePath,
              // LCOV_EXCL_START
              "write-address"));
              // LCOV_EXCL_STOP
    }
    for (auto* dataTerm : writePort.data) {
      pendingWritePort.dataTermIDs.push_back(
          getRequiredInstanceTermID(
              termIDsByBitTerm, dataTerm, instancePath, "write-data"));
    }
    for (auto* maskTerm : writePort.mask) {
      pendingWritePort.maskTermIDs.push_back(
          getRequiredInstanceTermID(
              termIDsByBitTerm, maskTerm, instancePath, "write-mask"));
    }
    for (const auto& extraWriteTerms : writePort.extraWriteInputs) {
      std::vector<naja::DNL::DNLID> pendingExtraTerms;  // LCOV_EXCL_LINE
      pendingExtraTerms.reserve(extraWriteTerms.size());  // LCOV_EXCL_LINE
      for (auto* extraTerm : extraWriteTerms) {  // LCOV_EXCL_LINE
        pendingExtraTerms.push_back(  // LCOV_EXCL_LINE
            getRequiredInstanceTermID(  // LCOV_EXCL_LINE
                termIDsByBitTerm,
                extraTerm,  // LCOV_EXCL_LINE
                instancePath,  // LCOV_EXCL_LINE
                "extra-write"));
      }
      pendingWritePort.extraWriteInputTermIDs.push_back(  // LCOV_EXCL_LINE
          std::move(pendingExtraTerms));
    }  // LCOV_EXCL_LINE
    // The clock of this port: the ports that are switched off are not kept,
    // so the kept ones are not at the index they have in the interface.
    if (const auto termIt = termIDsByBitTerm.find(
            writePort.clock != nullptr ? writePort.clock : interface.clock);
        termIt != termIDsByBitTerm.end()) {
      pendingWritePort.clockTermID = termIt->second;
    }
    pending.writePorts.push_back(std::move(pendingWritePort));
  }

  for (const auto& writePort : interface.writePorts) {
    const naja::NL::SNLBitTerm* clock =
        writePort.clock != nullptr ? writePort.clock : interface.clock;
    const auto termIt = termIDsByBitTerm.find(clock);
    if (clock == nullptr || termIt == termIDsByBitTerm.end()) {
      pending.writeClockMissing = true;
    } else if (std::find(pending.writeClockTermIDs.begin(),
                         pending.writeClockTermIDs.end(),
                         termIt->second) == pending.writeClockTermIDs.end()) {
      pending.writeClockTermIDs.push_back(termIt->second);
    }
  }

  ctx.pendingMemoryInstances.push_back(std::move(pending));
}

void appendPendingTransitionsForInstance(
    ExtractContext& ctx,
    SequentialDesignModel& model,
    const SequentialInstanceScan& scan) {
  auto markOpaqueOutput = [&](naja::DNL::DNLID termID,
                              const std::string& reason) {
    const auto keyIt = ctx.inputKeyByTerm.find(termID);
    if (keyIt == ctx.inputKeyByTerm.end()) {
      return;
    }
    const auto& term = ctx.dnl->getDNLTerminalFromID(termID);
    model.connectivitySkipInfoByKey.insert_or_assign(
        keyIt->second,
        makeOpaqueInternalSkip(term, reason));
  };
  auto markOpaqueState = [&](size_t stateIndex, const std::string& reason) {
    for (const auto& stateOutput : scan.stateOutputs) {
      if (stateOutput.stateIndex == stateIndex) {
        markOpaqueOutput(stateOutput.termID, reason);
      }
    }
  };

  for (const auto& opaqueOutput : scan.opaqueStateOutputs) {
    markOpaqueOutput(opaqueOutput.termID, opaqueOutput.reason);
  }
  for (size_t stateIndex = 0;
       stateIndex < scan.opaqueStateReasons.size(); ++stateIndex) {
    if (scan.opaqueStateReasons[stateIndex].has_value()) {
      markOpaqueState(stateIndex, *scan.opaqueStateReasons[stateIndex]);
    }
  }

  if (scan.model == nullptr) {
    return;
  }

  std::vector<const StateOutputTerm*> primaryOutputs(scan.model->states.size(), nullptr);
  for (const auto& output : scan.stateOutputs) {
    auto*& primary = primaryOutputs.at(output.stateIndex);
    if (primary == nullptr || (primary->complemented && !output.complemented)) {
      primary = &output;
    }
  }
  std::vector<PendingStateReference> stateReferences(primaryOutputs.size());
  for (size_t stateIndex = 0; stateIndex < primaryOutputs.size(); ++stateIndex) {
    if (const auto* output = primaryOutputs[stateIndex]) {
      stateReferences[stateIndex] = {output->termID, output->complemented};
    }
  }
  std::vector<PendingPinTerm> clockTermIDs;
  std::unordered_set<naja::DNL::DNLID> seenClockTerms;
  using Operator =
      naja::NL::SNLDesignModeling::BooleanExpression::Operator;
  for (const auto& node : scan.model->clockedOn.nodes) {
    if (node.operation != Operator::Term) {
      continue;
    }
    const auto termIt = scan.modelTermIDs.find(node.term);
    if (termIt != scan.modelTermIDs.end() &&
        seenClockTerms.insert(termIt->second.termID).second) {
      clockTermIDs.push_back(termIt->second);
    }
  }

  std::vector<std::optional<PendingTransition>> pendingByState(
      primaryOutputs.size());
  for (size_t stateIndex = 0; stateIndex < primaryOutputs.size(); ++stateIndex) {
    if (primaryOutputs[stateIndex] == nullptr) {
      continue;
    }
    if (scan.opaqueStateReasons[stateIndex].has_value()) {
      continue;
    }
    const auto& stateOutput = *primaryOutputs[stateIndex];

    PendingTransition pending;
    pending.stateTermID = stateOutput.termID;
    pending.stateKey = ctx.inputKeyByTerm.at(pending.stateTermID);
    pending.stateOutputIsComplemented = stateOutput.complemented;
    pending.modelStateIndex = stateIndex;
    pending.modelTermIDs = scan.modelTermIDs;
    pending.stateReferences = stateReferences;
    pending.sequentialState = &scan.model->states[stateIndex];
    pending.clockedOn = &scan.model->clockedOn;
    pending.clockTermIDs = clockTermIDs;
    pending.isLatch = scan.isLatch;
    pending.region = scan.region;

    for (const auto& candidate : scan.stateOutputs) {
      if (candidate.termID == stateOutput.termID ||
          candidate.stateIndex != stateIndex ||
          candidate.complemented == stateOutput.complemented) {
        continue;
      }
      const SignalKey complementedKey = ctx.inputKeyByTerm.at(candidate.termID);
      pending.complementedStateKeys.push_back(complementedKey);
    }
    pendingByState[stateIndex] = std::move(pending);
  }

  bool foundNewOpaqueState = false;
  do {
    foundNewOpaqueState = false;
    for (size_t stateIndex = 0; stateIndex < pendingByState.size(); ++stateIndex) {
      auto& pending = pendingByState[stateIndex];
      if (!pending.has_value()) {
        continue;
      }
      if (const auto reason = getPendingTransitionUnsupportedReason(
              *pending,
              ctx.inputKeyByTerm,
              model.connectivitySkipInfoByKey)) {
        markOpaqueState(stateIndex, *reason);
        pending.reset();
        foundNewOpaqueState = true;
      }
    }
  } while (foundNewOpaqueState);

  for (auto& pending : pendingByState) {
    if (!pending.has_value()) {
      continue;
    }
    for (const auto& complementedKey : pending->complementedStateKeys) {
      model.complementedStateRelations.push_back(
          {pending->stateKey, complementedKey});
    }
    ctx.pendingTransitions.push_back(std::move(*pending));
  }
}

// Reads the canonical INIT digit ("<width>'b<msb...lsb>", lowercase 0/1/x/z)
// for the given state output terminal, in the storage element's own polarity.
// The naja frontends always store INIT in this form with the width of the Q
// output; anything else is treated as absent and leaves the state
// unconstrained.
std::optional<bool> readDFFInitDigitForStateTerm(
    const naja::DNL::DNLTerminalFull& term) {
  if (term.isNull() || term.isTopPort()) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }
  const auto* snlInstance = term.getDNLInstance().getSNLInstance();
  if (snlInstance == nullptr) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }
  const auto* initParam =
      snlInstance->getInstParameter(naja::NL::NLName("INIT"));
  if (initParam == nullptr) {
    return std::nullopt;
  }
  const std::string value = initParam->getValue();
  const auto basePos = value.find('\'');
  if (basePos == std::string::npos || basePos + 2 >= value.size() ||
      (value[basePos + 1] != 'b' && value[basePos + 1] != 'B')) {
    return std::nullopt;  // non-canonical INIT
  }
  const size_t width = value.size() - (basePos + 2);
  size_t digitIndex = 0;  // into the MSB-first digit string
  if (const auto* busBit =
          dynamic_cast<const naja::NL::SNLBusTermBit*>(term.getSnlBitTerm())) {
    const auto* bus = busBit->getBus();
    if (width != static_cast<size_t>(bus->getWidth())) {
      return std::nullopt;  // INIT width must match the Q output width
    }
    // Digit 0 of the canonical form is the bus MSB, for either ascending or
    // descending ranges.
    const auto msb = bus->getMSB();
    const auto bit = busBit->getBit();
    digitIndex = static_cast<size_t>(msb >= bit ? msb - bit : bit - msb);
  } else if (width != 1) {
    return std::nullopt;  // LCOV_EXCL_LINE
  }
  switch (std::tolower(static_cast<unsigned char>(value[basePos + 2 + digitIndex]))) {
    case '0':
      return false;
    case '1':
      return true;
    default:
      return std::nullopt;  // x/z leave the state unconstrained
  }
}

// Transfers DFF INIT metadata onto the extracted model. Each state key holds
// values in its own observed pin polarity: the primary key follows
// stateOutputIsComplemented (mirroring the next-state build) and complemented
// keys get the opposite value.
void harvestInitialStateValues(ExtractContext& ctx, SequentialDesignModel& model) {
  size_t harvested = 0;
  for (const auto& pending : ctx.pendingTransitions) {
    const auto& term = ctx.dnl->getDNLTerminalFromID(pending.stateTermID);
    const auto digit = readDFFInitDigitForStateTerm(term);
    if (!digit.has_value()) {
      continue;
    }
    const bool value = pending.stateOutputIsComplemented ? !*digit : *digit;
    model.initialStateValueByKey.emplace(pending.stateKey, value);
    for (const auto& complementedKey : pending.complementedStateKeys) {
      model.initialStateValueByKey.emplace(complementedKey, !value);
    }
    ++harvested;
  }
  if (ctx.secDiagEnabled && harvested > 0) {
    fprintf(stderr,
            "SEC diag: extract(%s) harvested initial state values=%zu\n",
            ctx.topName.c_str(), harvested);
    fflush(stderr);
  }
}

// Why SEC does not model a memory with a write port, or nothing if it does. The
// memory of a library cell does not say when its read data changes.
std::string memoryLeftOutReason(
    const naja::DNL::DNLInstanceFull& instance,
    const naja::NL::SNLDesignModeling::MemoryInterface& interface) {
  if (!NLDB0::isMemory(instance.getSNLInstance()->getModel())) {
    return "A memory of a library cell is not modelled: the cell shows no read clock";
  }
  const size_t limit = KEPLER_FORMAL::Config::getSecMemoryBitLimit();
  const size_t bits = interface.depth * interface.width;
  return limit == 0 || bits <= limit
             ? std::string()
             : "A memory of " + std::to_string(bits) + " bits is over the limit of " +
                   std::to_string(limit) +
                   " bits (sec_memory_bit_limit, --sec-memory-bit-limit)";
}

void collectSequentialTransitions(ExtractContext& ctx, SequentialDesignModel& model) {
  // Record enough pin information to reconstruct Q' after the combinational
  // Boolean expressions have been built.
  for (auto leafID : ctx.dnl->getLeaves()) {
    if (ctx.boundary && ctx.boundary->containsInstance(leafID)) {
      continue;
    }
    const auto& instance = ctx.dnl->getDNLInstanceFromID(leafID);
    std::string leftOutMemory;
    if (naja::NL::SNLDesignModeling::hasMemoryInterface(
            instance.getSNLInstance()->getModel())) {
      const auto interface = naja::NL::SNLDesignModeling::getMemoryInterface(
          instance.getSNLInstance());
      if (supportsStructuredMemoryModel(interface)) {
        if (ctx.clockLevels) {
          leftOutMemory = memoryLeftOutReason(instance, interface);
        }
        if (leftOutMemory.empty()) {
          appendPendingMemoryInstance(ctx, model, instance);
          continue;
        }
      }
    }
    auto scan = scanSequentialInstance(instance);
    if (!scan.has_value()) {
      continue;
    }
    for (auto& output : scan->opaqueStateOutputs) {
      output.reason = leftOutMemory.empty() ? output.reason : leftOutMemory;
    }
    appendPendingTransitionsForInstance(ctx, model, *scan);
  }
  harvestInitialStateValues(ctx, model);
}

std::vector<naja::DNL::DNLID> collectInitialObservedTerms(const ExtractContext& ctx) {
  std::vector<naja::DNL::DNLID> initialObservedTerms;
  initialObservedTerms.reserve(ctx.topOutputKeyByTerm.size());
  std::unordered_set<naja::DNL::DNLID> initialObservedTermSet;
  for (const auto& [termID, _] : ctx.topOutputKeyByTerm) {
    if (ctx.opaqueSkippedTopOutputTerms.find(termID) !=
        ctx.opaqueSkippedTopOutputTerms.end()) {
      continue;
    }
    if (initialObservedTermSet.insert(termID).second) {
      initialObservedTerms.push_back(termID);
    }
  }
  return initialObservedTerms;
}

void buildInitialObservedOutputClouds(ExtractContext& ctx) {
  const auto initialObservedTerms = collectInitialObservedTerms(ctx);
  std::unordered_set<naja::DNL::DNLID> collectedOutputSet(
      ctx.builder.getOutputs().begin(), ctx.builder.getOutputs().end());
  std::vector<naja::DNL::DNLID> initialMaterializedOutputs;
  initialMaterializedOutputs.reserve(initialObservedTerms.size());
  for (const auto outputTermID : initialObservedTerms) {
    if (collectedOutputSet.find(outputTermID) != collectedOutputSet.end()) {
      initialMaterializedOutputs.push_back(outputTermID);
    }
  }
  ctx.builder.setOutputs(initialMaterializedOutputs);
  ctx.builder.setStopAtOpaqueInternalOutputs(true);
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) initial_observed_outputs=%zu\n",
        ctx.topName.c_str(),
        initialMaterializedOutputs.size());
    fflush(stderr);
  }

  // Materialize the combinational BoolExpr DAGs for the design boundary.
  if (ctx.secDiagEnabled) {
    fprintf(stderr, "SEC diag: extract(%s) build begin\n", ctx.topName.c_str());
    fflush(stderr);
  }
  ctx.builder.build();
  if (ctx.secDiagEnabled) {
    fprintf(stderr, "SEC diag: extract(%s) build end\n", ctx.topName.c_str());
    fflush(stderr);
  }
}

void orderComplementedStateBitsByPrimary(SequentialDesignModel& model) {
  if (model.complementedStateRelations.empty() || model.stateBits.size() < 2) {
    return;
  }

  struct ComplementRole {
    SignalKey canonicalPrimaryKey;
    bool isComplementedOutput = false;
  };

  std::unordered_map<SignalKey, ComplementRole, SignalKeyHash> complementRoles;
  for (const auto& relation : model.complementedStateRelations) {
    complementRoles.emplace(
        relation.primaryKey,
        ComplementRole{relation.primaryKey, false});
    complementRoles.emplace(
        relation.complementedKey,
        ComplementRole{relation.primaryKey, true});
  }

  // LCOV_EXCL_START
  const SignalKeyLess less;
  // LCOV_EXCL_STOP
  auto roleFor = [&](const SignalKey& key) -> ComplementRole {
    const auto it = complementRoles.find(key);
    if (it != complementRoles.end()) {
      return it->second;
    }
    return ComplementRole{key, false};
  };

  // Real NLName IDs expose construction order. If a complemented pin is
  // interned before its primary pin, the plain key sort can publish QN before
  // Q. Keep each primary/complement group ordered as primary first so SEC uses
  // the real state output as the canonical representative.
  std::sort(
      model.stateBits.begin(),
      model.stateBits.end(),
      [&](const SignalKey& lhs, const SignalKey& rhs) {
        const auto lhsRole = roleFor(lhs);
        const auto rhsRole = roleFor(rhs);
        if (lhsRole.canonicalPrimaryKey != rhsRole.canonicalPrimaryKey) {
          return less(lhsRole.canonicalPrimaryKey, rhsRole.canonicalPrimaryKey);
        }
        if (lhsRole.isComplementedOutput != rhsRole.isComplementedOutput) {
          return !lhsRole.isComplementedOutput;
        }
        return less(lhs, rhs);  // LCOV_EXCL_LINE
      });
}

void publishNormalizedBoundary(ExtractContext& ctx, SequentialDesignModel& model) {
  model.topInputKeys.assign(ctx.topInputKeys.begin(), ctx.topInputKeys.end());
  model.topOutputKeys.assign(ctx.topOutputKeys.begin(), ctx.topOutputKeys.end());
  model.environmentInputs.assign(ctx.environmentInputs.begin(), ctx.environmentInputs.end());
  model.stateBits.assign(ctx.stateBits.begin(), ctx.stateBits.end());
  orderComplementedStateBitsByPrimary(model);
  model.allObservedOutputs.assign(ctx.allObservedOutputs.begin(), ctx.allObservedOutputs.end());
  if (ctx.secDiagEnabled) {
    fprintf(
        // LCOV_EXCL_START
        stderr,
        // LCOV_EXCL_STOP
        "SEC diag: extract(%s) boundary normalized env=%zu state=%zu outputs=%zu pending=%zu\n",
        ctx.topName.c_str(),
        // LCOV_EXCL_START
        model.environmentInputs.size(),
        // LCOV_EXCL_STOP
        model.stateBits.size(),
        model.allObservedOutputs.size(),
        ctx.pendingTransitions.size());
    // LCOV_EXCL_START
    fflush(stderr);
    // LCOV_EXCL_STOP
  }
}

void recordBoundaryInputVars(
    const ExtractContext& ctx,
    const std::vector<naja::DNL::DNLID>& builderInputs,
    const std::vector<size_t>& termDNLID2varID,
    SequentialDesignModel& model) {
  // Preserve the symbolic variable chosen by the clause builder for each
  // aligned SEC input/state signal.
  for (const auto inputTermID : builderInputs) {
    const auto& term = ctx.dnl->getDNLTerminalFromID(inputTermID);
    if (!(ctx.boundary && ctx.boundary->isInput(inputTermID)) &&
        isConstantInternalOutputTerm(term)) {
      continue;
    }
    const auto keyIt = ctx.inputKeyByTerm.find(inputTermID);
    if (keyIt == ctx.inputKeyByTerm.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (inputTermID >= termDNLID2varID.size()) {
      continue;  // LCOV_EXCL_LINE
    }
    const size_t varID = termDNLID2varID[inputTermID];
    if (varID == static_cast<size_t>(-1) || varID < 2) {
      continue;  // LCOV_EXCL_LINE
    }
    model.inputVarByKey.emplace(keyIt->second, varID);
  }
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) mapped boundary vars=%zu\n",
        ctx.topName.c_str(),
        model.inputVarByKey.size());
    fflush(stderr);
  }
}

size_t getNextSyntheticVarID(const SequentialDesignModel& model) {
  size_t nextVarID = std::max<size_t>(2, model.syntheticVarFloor);
  for (const auto& [_, varID] : model.inputVarByKey) {
    nextVarID = std::max(nextVarID, varID + 1);
  }
  return nextVarID;
}

constexpr uint64_t kXConstantStateTag = uint64_t{1} << 61;

SignalKey xConstantStateKey(naja::DNL::DNLID isoID) {
  return {{kXConstantStateTag, static_cast<uint64_t>(isoID)}, {0}};
}

// The place of a state bit for what a memory gives outside its rows.
constexpr naja::NL::NLID::DesignObjectID kOutsideRows = 1;

bool isXConstantStateKey(const SignalKey& key) {
  return key.first.size() == 2 && key.first.front() == kXConstantStateTag;
}

// Drop the X-constant states no modeled cone reads, for example an X write
// enable that the structured-memory rules handled instead.
void pruneUnusedXConstantStates(SequentialDesignModel& model) {
  std::vector<SignalKey> xKeys;
  for (const auto& key : model.stateBits) {
    if (isXConstantStateKey(key)) {
      xKeys.push_back(key);
    }
  }
  if (xKeys.empty()) {
    return;
  }
  std::unordered_set<size_t> used;
  const auto collect = [&used](BoolExpr* expr) {
    if (expr != nullptr) {
      const auto support = expr->getSupportVars();
      used.insert(support.begin(), support.end());
    }
  };
  for (const auto& [_, expr] : model.observedOutputExprByKey) {
    collect(expr);
  }
  for (const auto& [key, expr] : model.nextStateExprByStateKey) {
    if (!isXConstantStateKey(key)) {
      collect(expr);
    }
  }
  for (const auto& key : xKeys) {
    if (used.contains(model.inputVarByKey.at(key))) {
      continue;
    }
    std::erase(model.stateBits, key);
    model.inputVarByKey.erase(key);
    model.nextStateExprByStateKey.erase(key);
    model.displayNameByKey.erase(key);
  }
}

// An X-constant literal (`1'bx`) becomes a state bit with no initial value
// whose next state is itself: permanently X under the dual-rail encoding, so a
// binary value on the other side is not a difference. A high-impedance value
// that logic reads, a `1'bz` literal or a net without a driver, is the same
// state. Register these before other synthetic state so later variable IDs
// are allocated above them.
void assignXConstantStateVars(
    const ExtractContext& ctx,
    SequentialDesignModel& model) {
  const auto& isoDB = naja::DNL::get()->getDNLIsoDB();
  for (const auto& [isoID, varID] : ctx.builder.getXConstantVars()) {
    const SignalKey key = xConstantStateKey(isoID);
    const auto& iso = isoDB.getIsoFromIsoIDconst(isoID);
    model.stateBits.push_back(key);
    model.inputVarByKey.emplace(key, varID);
    model.nextStateExprByStateKey.emplace(key, BoolExpr::Var(varID));
    model.displayNameByKey.emplace(
        key, (iso.isConstantX() ? "1'bx#" : iso.isConstantZ() ? "1'bz#" : "undriven#") +
                 std::to_string(isoID));
  }
}

// A primitive output that reads X somewhere, such as a VECTOR_SELECT whose
// offset can leave its vector, reads an unknown-read variable there: the same
// permanently-X state as an X literal, keyed by the output's iso. Builders of
// one DNL agree on these variables, so a pair seen again is the same state.
void assignUnknownReadStateVars(
    const std::vector<std::pair<naja::DNL::DNLID, size_t>>& unknownReadVars,
    SequentialDesignModel& model) {
  for (const auto& [isoID, varID] : unknownReadVars) {
    const SignalKey key = xConstantStateKey(isoID);
    if (model.inputVarByKey.emplace(key, varID).second) {
      model.stateBits.push_back(key);
      model.nextStateExprByStateKey.emplace(key, BoolExpr::Var(varID));
      model.displayNameByKey.emplace(key, "x-read#" + std::to_string(isoID));
    }
  }
}

void assignStructuredMemoryStateVars(
    const ExtractContext& ctx,
    SequentialDesignModel& model) {
  size_t nextVarID = getNextSyntheticVarID(model);
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    for (const auto& cellState : pendingMemory.cellStates) {
      model.stateBits.push_back(cellState.key);
      model.inputVarByKey.emplace(cellState.key, nextVarID++);
    }
  }
}

std::vector<naja::DNL::DNLID> collectStructuredMemoryDependencyTerms(
    const ExtractContext& ctx) {
  std::vector<naja::DNL::DNLID> termIDs;
  std::unordered_set<naja::DNL::DNLID> seen;
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    if (pendingMemory.resetTermID.has_value() &&
        seen.insert(*pendingMemory.resetTermID).second) {
      termIDs.push_back(*pendingMemory.resetTermID);
    }
    if (pendingMemory.writeClockTermID.has_value() &&
        seen.insert(*pendingMemory.writeClockTermID).second) {
      termIDs.push_back(*pendingMemory.writeClockTermID);
    }
    for (const auto termID : pendingMemory.writeClockTermIDs) {
      if (seen.insert(termID).second) {
        termIDs.push_back(termID);
      }
    }
    for (const auto& readPort : pendingMemory.readPorts) {
      for (const auto termID : readPort.addressTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
      for (const auto termID : readPort.enableTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
      for (const auto& termID : {readPort.clockTermID, readPort.resetTermID}) {
        if (termID.has_value() && seen.insert(*termID).second) {
          termIDs.push_back(*termID);
        }
      }
    }
    for (const auto& writePort : pendingMemory.writePorts) {
      for (const auto termID : writePort.addressTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
      for (const auto termID : writePort.dataTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
      for (const auto termID : writePort.maskTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
      for (const auto termID : writePort.enableTermIDs) {
        if (seen.insert(termID).second) {
          termIDs.push_back(termID);
        }
      }
    }
  }
  return termIDs;
}

BuiltObservedExpr materializeStructuredMemoryTermExpr(
    naja::DNL::DNLID termID,
    std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm,
    // LCOV_EXCL_START
    const std::vector<naja::DNL::DNLID>& builderInputs,
    const std::vector<naja::DNL::DNLID>& builderOutputs,
    const std::vector<size_t>& termDNLID2varID) {
  BuiltObservedExpr result;
  // LCOV_EXCL_STOP
  if (const auto exprIt = outputExprByTerm.find(termID);
      exprIt != outputExprByTerm.end()) {
    // LCOV_EXCL_START
    result.expr = exprIt->second;
    return result;
  }

  auto* dnl = naja::DNL::get();
  const std::string displayName =
      dnl == nullptr ? ("term#" + std::to_string(termID))
                     : getTerminalDisplayName(dnl->getDNLTerminalFromID(termID));


// LCOV_EXCL_STOP
  if (const auto skippedIt = skippedOutputsByTerm.find(termID);
      // LCOV_EXCL_START
      skippedIt != skippedOutputsByTerm.end()) {
    if (const auto connectivitySkip = getConnectivitySkipInfo(skippedIt->second);
        connectivitySkip.has_value()) {
      result.connectivitySkip = ConnectivitySkipInfo{
          connectivitySkip->origin,
          "Structured memory dependency `" + displayName +
              "` was skipped because " + connectivitySkip->detail};
              // LCOV_EXCL_STOP
      return result;
    // LCOV_EXCL_START
    }
    result.unsupportedReason =  // LCOV_EXCL_LINE
        "Structured memory dependency `" + displayName +  // LCOV_EXCL_LINE
        "` is unsupported: " + skippedIt->second.detail;  // LCOV_EXCL_LINE
    return result;  // LCOV_EXCL_LINE
    // LCOV_EXCL_STOP
  }

  const auto built = buildObservedExprForTerm(  // LCOV_EXCL_LINE
      termID,  // LCOV_EXCL_LINE
      outputExprByTerm,  // LCOV_EXCL_LINE
      builderInputs,  // LCOV_EXCL_LINE
      builderOutputs,  // LCOV_EXCL_LINE
      termDNLID2varID);  // LCOV_EXCL_LINE
  if (built.expr != nullptr) {  // LCOV_EXCL_LINE
    outputExprByTerm.emplace(termID, built.expr);  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    return built;  // LCOV_EXCL_LINE
  }
  if (built.connectivitySkip.has_value()) {  // LCOV_EXCL_LINE
  // LCOV_EXCL_STOP
    result.connectivitySkip = ConnectivitySkipInfo{  // LCOV_EXCL_LINE
        built.connectivitySkip->origin,  // LCOV_EXCL_LINE
        "Structured memory dependency `" + displayName +  // LCOV_EXCL_LINE
            "` was skipped because " +  // LCOV_EXCL_LINE
            built.connectivitySkip->detail};  // LCOV_EXCL_LINE
    return result;  // LCOV_EXCL_LINE
  }
  result.unsupportedReason =  // LCOV_EXCL_LINE
      "Structured memory dependency `" + displayName +  // LCOV_EXCL_LINE
      "` is unsupported: " +  // LCOV_EXCL_LINE
      built.unsupportedReason;  // LCOV_EXCL_LINE
  return result;  // LCOV_EXCL_LINE
}

bool isNoDriverSkippedStructuredMemoryTerm(
    naja::DNL::DNLID termID,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm) {
  const auto skippedIt = skippedOutputsByTerm.find(termID);
  if (skippedIt == skippedOutputsByTerm.end()) {
    return false;
  }
  const auto connectivitySkip = getConnectivitySkipInfo(skippedIt->second);  // LCOV_EXCL_LINE
  return connectivitySkip.has_value() &&  // LCOV_EXCL_LINE
         // UnknownConstant only refines the diagnostic of the old NoDriver case.
         (connectivitySkip->origin == ConnectivitySkipOrigin::NoDriver ||
          connectivitySkip->origin == ConnectivitySkipOrigin::UnknownConstant);
}

bool isDisabledMemoryWriteEnable(
    naja::DNL::DNLID termID,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm) {
  return isDisabledMemoryWriteEnable(termID) ||
         isNoDriverSkippedStructuredMemoryTerm(termID, skippedOutputsByTerm);
}

// The word of `address` in a memory of `depth` words, `word(row)`, or `outside`
// for an address past the last one.
BoolExpr* selectWord(const std::vector<BoolExpr*>& address, size_t depth,
                     const std::function<BoolExpr*(size_t)>& word, BoolExpr* outside,
                     size_t bits, size_t row = 0) {
  if (row >= depth) {
    return outside;
  }
  if (bits == 0) {
    return word(row);
  }
  BoolExpr* low = selectWord(address, depth, word, outside, bits - 1, row);
  BoolExpr* high =
      selectWord(address, depth, word, outside, bits - 1, row + (size_t{1} << (bits - 1)));
  return low == high ? low : makeIte(address[bits - 1], high, low);
}

// The memories with a write port as registers.
//
// A memory is a grid of registers, and the normal model of one has a next-state
// function for each of its bits: Baumgartner, Case and Mony, "Coping with Moore's
// Law (and More): Supporting Arrays in State-of-the-Art Model Checkers", FMCAD
// 2010, definition 2; Velev, Bryant and Jain, "Efficient Modeling of Memory Arrays
// in Symbolic Simulation", CAV 1997, section 1. So every bit gets the pins of a
// flip-flop here, and from there on the rules and the left-out cases of flip-flops
// hold for it (ClockLevels.cpp):
// - Its clock is the clock of the write port. Its data is the written bit if the
//   port is enabled, the mask is on and the address selects its row, and else the
//   bit itself (FMCAD 2010, figure 1, for the edge and the enable). An address
//   outside the rows selects none.
// - Of several ports of one always block the last one wins (FMCAD 2010, the text
//   after definition 2: write ports have a specified precedence). A mask makes one
//   memory for each column of it, which is our reading.
// - No article orders the ports of separate blocks. A bit that more than one of
//   them can write is left out, which is ours.
// - A read without a clock gives the word of the address (FMCAD 2010, figure 1). A
//   clocked one is a flip-flop that takes this word from before the step and else
//   keeps its value (CAV 1997, section 4). One that passes new data on takes the
//   data of a port that writes the same address in the step (FMCAD 2010,
//   write-before-read); one that keeps its data on a write is not enabled then.
//   Both need the write clock to rise in the same step. That holds because a read
//   that depends on a write on another clock is left out below.
// - Outside the rows a read gives an unknown value (FMCAD 2010, the same text: the
//   read data is random), one for each design, port and bit.
// - A reset loads the declared word of the memory, or of the read port, and comes
//   before the enable, like that of a flip-flop.
//
// A pin without a driver, or tied to x or z, is unknown, as on a flip-flop: nothing
// here takes it for 0.
void buildMemoryRegisters(
    ExtractContext& ctx,
    SequentialDesignModel& model,
    const std::vector<naja::DNL::DNLID>& builderInputs,
    const std::vector<naja::DNL::DNLID>& builderOutputs,
    const std::vector<size_t>& termDNLID2varID,
    std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm) {
  using ResetMode = naja::NL::SNLDesignModeling::MemoryResetMode;
  using ReadMode = naja::NL::SNLDesignModeling::MemoryReadPort::Mode;
  size_t nextVar = getNextSyntheticVarID(model);
  const auto unknownValue = [&](naja::DNL::DNLID termID, std::vector<size_t> place,
                                std::string name) {
    SignalKey key{{kXConstantStateTag, static_cast<uint64_t>(termID)}, {}};
    for (const size_t part : place) {
      key.second.push_back(static_cast<naja::NL::NLID::DesignObjectID>(part));
    }
    BoolExpr* value = BoolExpr::Var(nextVar++);
    model.stateBits.push_back(key);
    model.inputVarByKey.emplace(key, value->getId());
    model.nextStateExprByStateKey.emplace(key, value);
    model.displayNameByKey.emplace(key, std::move(name));
    return value;
  };
  const auto leaveOut = [&](const SignalKey& key, const std::string& reason) {
    model.connectivitySkipInfoByKey.emplace(
        key, ConnectivitySkipInfo{ConnectivitySkipOrigin::OpaqueInternal, reason});
  };
  const auto isLow = [](ResetMode mode) {
    return mode == ResetMode::AsyncLow || mode == ResetMode::SyncLow;
  };
  const auto isAsync = [](ResetMode mode) {
    return mode == ResetMode::AsyncLow || mode == ResetMode::AsyncHigh;
  };

  for (const auto& memory : ctx.pendingMemoryInstances) {
    // What a pin reads, or null and the reason in `skip`.
    const auto pin = [&](naja::DNL::DNLID termID,
                         std::optional<ConnectivitySkipInfo>& skip) -> BoolExpr* {
      const auto built = materializeStructuredMemoryTermExpr(
          termID, outputExprByTerm, skippedOutputsByTerm, builderInputs, builderOutputs,
          termDNLID2varID);
      if (built.expr == nullptr && !skip.has_value()) {
        skip = built.connectivitySkip.has_value()
                   ? *built.connectivitySkip
                   : ConnectivitySkipInfo{ConnectivitySkipOrigin::OpaqueInternal,
                                          built.unsupportedReason};  // LCOV_EXCL_LINE
      }
      return built.expr;
    };
    const auto pinsOf = [&](const std::vector<naja::DNL::DNLID>& termIDs,
                            std::optional<ConnectivitySkipInfo>& skip) {
      std::vector<BoolExpr*> exprs;
      for (const auto termID : termIDs) {
        exprs.push_back(pin(termID, skip));
      }
      return exprs;
    };
    // The pins of a register with the reset `active` that loads `digit`.
    const auto addReset = [&](StatePins& pins, BoolExpr* active, ResetMode mode, char digit,
                              const std::function<BoolExpr*()>& unknownDigit) {
      if (active == nullptr) {
        return true;
      }
      const bool known = digit == '0' || digit == '1';
      if (isAsync(mode)) {
        (digit == '1' ? pins.preset : pins.clear) = active;
        return known;
      }
      BoolExpr* loaded = !known         ? unknownDigit()
                         : digit == '1' ? BoolExpr::createTrue()
                                        : BoolExpr::createFalse();
      pins.data = makeIte(active, loaded, pins.data);
      return true;
    };
    const auto addRegister = [&](const SignalKey& key, const StatePins& pins) {
      model.pinsByStateKey.emplace(key, pins);
      model.nextStateExprByStateKey.emplace(key, pins.data);
    };
    constexpr const char* kUnknownAsyncReset =
        "An asynchronous reset that loads an unknown value is not modelled";
    const naja::DNL::DNLID anyRead = memory.readPorts.front().dataTermIDs.front();

    struct WritePort {
      BoolExpr* clock = nullptr;
      std::vector<BoolExpr*> address;
      std::vector<BoolExpr*> data;
      std::vector<BoolExpr*> mask;
      BoolExpr* enable = nullptr;
      // Whether the mask of the column `bit` is not tied to 0.
      bool canWrite(size_t bit) const {
        return mask.empty() || mask[bit] != BoolExpr::createFalse();
      }
      BoolExpr* when(BoolExpr* condition, size_t bit) const {
        return mask.empty() ? condition : BoolExpr::And(condition, mask[bit]);
      }
    };
    std::optional<ConnectivitySkipInfo> writeSkip;
    std::vector<WritePort> writePorts;
    for (const auto& port : memory.writePorts) {
      auto& built = writePorts.emplace_back();
      built.clock = pin(*port.clockTermID, writeSkip);
      built.address = pinsOf(port.addressTermIDs, writeSkip);
      built.data = pinsOf(port.dataTermIDs, writeSkip);
      built.mask = pinsOf(port.maskTermIDs, writeSkip);
      const auto enables = pinsOf(port.enableTermIDs, writeSkip);
      if (!writeSkip.has_value()) {
        built.enable = makeAndChain(enables);
      }
    }
    BoolExpr* reset = nullptr;
    if (memory.resetTermID.has_value()) {
      reset = pin(*memory.resetTermID, writeSkip);
      reset = reset != nullptr && isLow(memory.resetMode) ? BoolExpr::Not(reset) : reset;
    }

    // Per write port, whether it writes the row.
    std::vector<std::vector<BoolExpr*>> writesRow(writePorts.size());
    for (size_t p = 0; p < writePorts.size() && !writeSkip.has_value(); ++p) {
      for (size_t row = 0; row < memory.depth; ++row) {
        writesRow[p].push_back(BoolExpr::And(
            writePorts[p].enable, buildAddressEqualsExpr(writePorts[p].address, row)));
      }
    }
    std::vector<std::vector<BoolExpr*>> cells(memory.width);
    for (const auto& cell : memory.cellStates) {
      const size_t bit = cell.bitIndex;
      BoolExpr* own = BoolExpr::Var(model.inputVarByKey.at(cell.key));
      cells[bit].push_back(own);
      model.memoryCells.insert(cell.key);
      if (writeSkip.has_value()) {
        model.connectivitySkipInfoByKey.emplace(cell.key, *writeSkip);
        continue;
      }
      StatePins pins;
      pins.clock = writePorts.front().clock;
      pins.data = own;
      size_t writers = 0;
      for (size_t p = 0; p < writePorts.size(); ++p) {
        const auto& port = writePorts[p];
        if (!port.canWrite(bit)) {
          continue;
        }
        ++writers;
        pins.clock = port.clock;
        pins.data = makeIte(port.when(writesRow[p][cell.cellIndex], bit), port.data[bit], pins.data);
      }
      if (memory.separateWritePorts && writers > 1) {
        leaveOut(cell.key, "A memory bit that write ports of separate blocks can write is not "
                           "modelled: nothing gives their order");
        continue;
      }
      const size_t digitAt = cell.cellIndex * memory.width + bit;
      if (!addReset(pins, reset, memory.resetMode, reset == nullptr ? 'x' : memory.resetDigits[digitAt],
                    [&] {
                      return unknownValue(anyRead, {2, cell.cellIndex, bit},
                                          cell.displayName + "#reset");
                    })) {
        leaveOut(cell.key, kUnknownAsyncReset);
        continue;
      }
      addRegister(cell.key, pins);
    }

    struct ReadPort {
      std::optional<ConnectivitySkipInfo> skip;
      std::vector<BoolExpr*> address;
      BoolExpr* clock = nullptr;
      BoolExpr* enable = nullptr;
      BoolExpr* reset = nullptr;
      // Per write port, whether it writes the word that is read.
      std::vector<BoolExpr*> written;
    };
    std::vector<ReadPort> readPorts;
    for (const auto& port : memory.readPorts) {
      auto& built = readPorts.emplace_back();
      built.address = pinsOf(port.addressTermIDs, built.skip);
      if (!port.clockTermID.has_value()) {
        continue;
      }
      built.clock = pin(*port.clockTermID, built.skip);
      auto enables = pinsOf(port.enableTermIDs, built.skip);
      if (port.resetTermID.has_value()) {
        built.reset = pin(*port.resetTermID, built.skip);
        built.reset = built.reset != nullptr && isLow(port.resetMode) ? BoolExpr::Not(built.reset)
                                                                      : built.reset;
      }
      if (!built.skip.has_value() && port.mode != ReadMode::ReadFirst) {
        // The write has to be one of this very step, which the rule for the
        // flip-flop of the read sees only if both have one clock.
        if (std::any_of(writePorts.begin(), writePorts.end(),
                        [&](const auto& write) { return write.clock != built.clock; })) {
          built.skip = writeSkip.value_or(ConnectivitySkipInfo{
              ConnectivitySkipOrigin::OpaqueInternal,
              "A read that depends on a write on another clock is not modelled"});
        }
        for (const auto& write : writePorts) {
          if (built.skip.has_value()) {
            break;
          }
          BoolExpr* same = write.enable;
          for (size_t i = 0; i < built.address.size(); ++i) {
            same = BoolExpr::And(
                same, BoolExpr::Not(BoolExpr::Xor(write.address[i], built.address[i])));
          }
          built.written.push_back(same);
        }
      }
      if (!built.skip.has_value()) {
        for (BoolExpr*& enable : enables) {
          enable = port.enableActiveLow ? BoolExpr::Not(enable) : enable;
        }
        built.enable = makeAndChain(enables);
      }
    }
    for (const auto& output : memory.readOutputs) {
      const auto& declared = memory.readPorts[output.portIndex];
      const auto& port = readPorts[output.portIndex];
      const size_t bit = output.bitIndex;
      if (declared.clockTermID.has_value()) {
        model.memoryReadRegisters.insert(output.key);
      }
      if (port.skip.has_value()) {
        model.connectivitySkipInfoByKey.emplace(output.key, *port.skip);
        continue;
      }
      const naja::DNL::DNLID termID = declared.dataTermIDs[bit];
      const std::string& name = model.displayNameByKey.at(output.key);
      const size_t abits = port.address.size();
      const bool leavesRows =
          abits < std::numeric_limits<size_t>::digits && memory.depth >> abits != 0
              ? false
              : true;
      BoolExpr* word = selectWord(
          port.address, memory.depth, [&](size_t row) { return cells[bit][row]; },
          leavesRows ? unknownValue(termID, {kOutsideRows}, name + "#outside") : nullptr,
          abits);
      if (!declared.clockTermID.has_value()) {
        // This formula takes the place of the variable once the cones are built.
        model.nextStateExprByStateKey.emplace(output.key, word);
        model.memoryReadExprByKey.emplace(output.key, word);
        continue;
      }
      BoolExpr* enable = port.enable;
      for (size_t p = 0; p < port.written.size(); ++p) {
        BoolExpr* written = writePorts[p].when(port.written[p], bit);
        if (declared.mode == ReadMode::NoChange) {
          enable = BoolExpr::And(enable, BoolExpr::Not(written));
          continue;
        }
        BoolExpr* inside = selectWord(
            port.address, memory.depth, [](size_t) { return BoolExpr::createTrue(); },
            BoolExpr::createFalse(), abits);
        word = makeIte(BoolExpr::And(written, inside), writePorts[p].data[bit], word);
      }
      StatePins pins;
      pins.clock = port.clock;
      pins.data = makeIte(enable, word, BoolExpr::Var(model.inputVarByKey.at(output.key)));
      if (!addReset(pins, port.reset, declared.resetMode, declared.resetValues[bit],
                    [&] { return unknownValue(termID, {3}, name + "#reset"); })) {
        leaveOut(output.key, kUnknownAsyncReset);
        continue;
      }
      if (const char digit = declared.initialValues[bit]; digit == '0' || digit == '1') {
        model.initialStateValueByKey.emplace(output.key, digit == '1');
      }
      addRegister(output.key, pins);
    }
  }
}

void buildStructuredMemoryTransitions(
    ExtractContext& ctx,
    SequentialDesignModel& model,
    const std::vector<naja::DNL::DNLID>& builderInputs,
    const std::vector<naja::DNL::DNLID>& builderOutputs,
    const std::vector<size_t>& termDNLID2varID,
    std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm) {
  for (auto& pendingMemory : ctx.pendingMemoryInstances) {
    auto markConnectivitySkipped = [&](const SignalKey& key,
                                       const ConnectivitySkipInfo& info) {
      model.connectivitySkipInfoByKey.emplace(key, info);
    };
    auto markWholeMemoryConnectivitySkipped =
        [&](const ConnectivitySkipInfo& info) {
          for (const auto& cellState : pendingMemory.cellStates) {
            // LCOV_EXCL_START
            markConnectivitySkipped(cellState.key, info);
          }
          // LCOV_EXCL_STOP
          for (const auto& readOutput : pendingMemory.readOutputs) {
            markConnectivitySkipped(readOutput.key, info);
          }
        };
    auto appendStructuredMemoryExpr =
        [&](naja::DNL::DNLID termID,
            std::vector<BoolExpr*>& exprs,
            std::optional<ConnectivitySkipInfo>& connectivitySkip) {
          const auto built = materializeStructuredMemoryTermExpr(
              termID,
              outputExprByTerm,
              skippedOutputsByTerm,
              builderInputs,
              builderOutputs,
              termDNLID2varID);
          if (built.expr != nullptr) {
            exprs.push_back(built.expr);
            return true;
          }
          if (built.connectivitySkip.has_value()) {
            connectivitySkip = *built.connectivitySkip;
            return false;
          }
          model.unsupportedReasons.push_back(built.unsupportedReason);  // LCOV_EXCL_LINE
          return false;  // LCOV_EXCL_LINE
        };

    std::vector<std::vector<BoolExpr*>> readAddressExprs;
    readAddressExprs.reserve(pendingMemory.readPorts.size());
    std::vector<std::optional<ConnectivitySkipInfo>> readPortSkips;
    readPortSkips.reserve(pendingMemory.readPorts.size());
    for (const auto& readPort : pendingMemory.readPorts) {
      std::vector<BoolExpr*> addressExprs;
      addressExprs.reserve(readPort.addressTermIDs.size());
      std::optional<ConnectivitySkipInfo> readPortSkip;
      for (const auto termID : readPort.addressTermIDs) {
        // Structured-memory dependency materialization can add extra
        // boundary roots that were not present in the original top-output
        // build. Read-address reconstruction must use that merged frontier,
        // otherwise a dependency found in the batch phase can disappear when
        // we rebuild the per-port expressions here.
        if (!appendStructuredMemoryExpr(termID, addressExprs, readPortSkip)) {
          break;
        }
      // LCOV_EXCL_START
      }
      // LCOV_EXCL_STOP
      readAddressExprs.push_back(std::move(addressExprs));
      readPortSkips.push_back(std::move(readPortSkip));
    }

    struct WritePortExprs {
      bool disabled = false;
      std::vector<BoolExpr*> addressExprs;
      std::vector<BoolExpr*> dataExprs;
      std::vector<BoolExpr*> maskExprs;
      std::vector<BoolExpr*> enableExprs;
    };
    // LCOV_EXCL_START
    std::vector<WritePortExprs> writePortExprs;
    writePortExprs.reserve(pendingMemory.writePorts.size());
    // LCOV_EXCL_STOP
    std::optional<ConnectivitySkipInfo> memorySkip;
    bool unsupportedMemoryDependency = false;
    // LCOV_EXCL_START
    auto appendWriteDependencyExpr =
    // LCOV_EXCL_STOP
        [&](naja::DNL::DNLID termID, std::vector<BoolExpr*>& exprs) {
          std::optional<ConnectivitySkipInfo> dependencySkip;
          if (appendStructuredMemoryExpr(termID, exprs, dependencySkip)) {
            // LCOV_EXCL_START
            return true;
            // LCOV_EXCL_STOP
          }
          if (dependencySkip.has_value()) {
            // LCOV_EXCL_START
            memorySkip = *dependencySkip;
          } else {
          // LCOV_EXCL_STOP
            unsupportedMemoryDependency = true;  // LCOV_EXCL_LINE
          }
          return false;
        // LCOV_EXCL_START
        };
        // LCOV_EXCL_STOP
    for (const auto& writePort : pendingMemory.writePorts) {
      WritePortExprs exprs;
      exprs.addressExprs.reserve(writePort.addressTermIDs.size());
      // LCOV_EXCL_START
      exprs.dataExprs.reserve(writePort.dataTermIDs.size());
      // LCOV_EXCL_STOP
      exprs.maskExprs.reserve(writePort.maskTermIDs.size());
      exprs.enableExprs.reserve(writePort.enableTermIDs.size());
      for (const auto termID : writePort.enableTermIDs) {
        if (isDisabledMemoryWriteEnable(termID, skippedOutputsByTerm)) {
          exprs.disabled = true;  // LCOV_EXCL_LINE
          break;  // LCOV_EXCL_LINE
        }
        if (!appendWriteDependencyExpr(termID, exprs.enableExprs)) {
          break;  // LCOV_EXCL_LINE
        }
        if (exprs.enableExprs.back() == BoolExpr::createFalse()) {
          exprs.disabled = true;
          break;
        }
      }
      // LCOV_EXCL_START
      if (memorySkip.has_value() || unsupportedMemoryDependency) {
      // LCOV_EXCL_STOP
        break;  // LCOV_EXCL_LINE
      }
      if (exprs.disabled) {
        writePortExprs.push_back(std::move(exprs));
        continue;
      }
      for (const auto termID : writePort.addressTermIDs) {
        if (!appendWriteDependencyExpr(termID, exprs.addressExprs)) {
          break;  // LCOV_EXCL_LINE
        }
      }
      if (memorySkip.has_value() || unsupportedMemoryDependency) {
        // LCOV_EXCL_START
        break;  // LCOV_EXCL_LINE
        // LCOV_EXCL_STOP
      }
      for (const auto termID : writePort.dataTermIDs) {
        if (!appendWriteDependencyExpr(termID, exprs.dataExprs)) {
          break;
        }
      }
      if (memorySkip.has_value() || unsupportedMemoryDependency) {
        break;
      }
      for (const auto termID : writePort.maskTermIDs) {
        if (!appendWriteDependencyExpr(termID, exprs.maskExprs)) {
          break;  // LCOV_EXCL_LINE
        }
      }
      if (memorySkip.has_value() || unsupportedMemoryDependency) {
        break;  // LCOV_EXCL_LINE
      }
      writePortExprs.push_back(std::move(exprs));
    }
    if (memorySkip.has_value()) {
      markWholeMemoryConnectivitySkipped(*memorySkip);
      continue;
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP
    if (unsupportedMemoryDependency) {
      continue;  // LCOV_EXCL_LINE
    }
    // A port that is switched off for good writes at no edge, so its clock is
    // not one of the memory. Cells that no port writes keep one clock.
    auto& writePorts = pendingMemory.writePorts;
    for (size_t i = writePorts.size(); i-- > 0;) {
      if (writePortExprs[i].disabled && writePorts.size() > 1) {
        writePortExprs.erase(writePortExprs.begin() + i);
        writePorts.erase(writePorts.begin() + i);
      }
    }
    std::erase_if(pendingMemory.writeClockTermIDs, [&](const auto termID) {
      return std::none_of(
          writePorts.begin(), writePorts.end(),
          [&](const auto& port) { return port.clockTermID == termID; });
    });

    BoolExpr* resetExpr = nullptr;
    if (pendingMemory.resetTermID.has_value()) {
      std::vector<BoolExpr*> resetExprs;
      std::optional<ConnectivitySkipInfo> resetSkip;
      if (!appendStructuredMemoryExpr(
              *pendingMemory.resetTermID, resetExprs, resetSkip)) {
        if (resetSkip.has_value()) {
          markWholeMemoryConnectivitySkipped(*resetSkip);
        // LCOV_EXCL_START
        }
        continue;
      }
      // LCOV_EXCL_STOP
      resetExpr = resetExprs.front();
    }
    const auto resetAssertedExpr = [&]() -> BoolExpr* {
      switch (pendingMemory.resetMode) {
        case naja::NL::SNLDesignModeling::MemoryResetMode::AsyncLow:
        // LCOV_EXCL_START
        case naja::NL::SNLDesignModeling::MemoryResetMode::SyncLow:
        // LCOV_EXCL_STOP
          return resetExpr == nullptr ? nullptr : BoolExpr::Not(resetExpr);
        case naja::NL::SNLDesignModeling::MemoryResetMode::AsyncHigh:
        case naja::NL::SNLDesignModeling::MemoryResetMode::SyncHigh:
          return resetExpr;  // LCOV_EXCL_LINE
        case naja::NL::SNLDesignModeling::MemoryResetMode::None:
        default:
          return nullptr;
      }
    }();

    for (const auto& exprs : writePortExprs) {
      for (const auto* pins : {&exprs.addressExprs, &exprs.dataExprs,
                               &exprs.enableExprs, &exprs.maskExprs}) {
        pendingMemory.writePinExprs.insert(pendingMemory.writePinExprs.end(),
                                           pins->begin(), pins->end());
      }
    }
    using ResetMode = naja::NL::SNLDesignModeling::MemoryResetMode;
    if (pendingMemory.resetMode == ResetMode::AsyncLow ||
        pendingMemory.resetMode == ResetMode::AsyncHigh) {
      pendingMemory.asyncResetExpr = resetAssertedExpr;
    }

    // Clock pins that carry one signal are one clock.
    const auto clockOf = [&](naja::DNL::DNLID termID) -> BoolExpr* {
      const auto clockIt = outputExprByTerm.find(termID);
      return clockIt == outputExprByTerm.end() || clockIt->second == nullptr ||
                     !clockIt->second->isValid()
                 ? nullptr
                 : clockIt->second;
    };
    auto& clockTermIDs = pendingMemory.writeClockTermIDs;
    if (clockTermIDs.size() > 1 && clockOf(clockTermIDs.front()) != nullptr &&
        std::all_of(clockTermIDs.begin(), clockTermIDs.end(),
                    [&](const auto termID) {
                      return clockOf(termID) == clockOf(clockTermIDs.front());
                    })) {
      clockTermIDs.resize(1);
    }
    // A gate on the write clock is modeled where the cell update is the writes
    // alone, all on one clock: no memory reset, and a read that is not clocked
    // with the cells.
    if (pendingMemory.asynchronousRead && clockTermIDs.size() == 1 &&
        !pendingMemory.writeClockMissing &&
        pendingMemory.resetMode == ResetMode::None) {
      pendingMemory.writeClockTermID = clockTermIDs.front();
    }

    // The write clock as built, its carrier still in it: until the clock
    // carriers are known it stands in for the gate, so that the state the gate
    // reads is kept with the cells. gateStructuredMemoryWritesByClock then
    // replaces it.
    BoolExpr* writeClockExpr = nullptr;
    if (pendingMemory.writeClockTermID.has_value()) {
      writeClockExpr = clockOf(*pendingMemory.writeClockTermID);
      if (writeClockExpr != nullptr) {
        pendingMemory.ungatedCellNextExprs.reserve(pendingMemory.cellStates.size());
      } else {
        pendingMemory.writeClockTermID.reset();
      }
    }

    std::vector<std::vector<BoolExpr*>> cellCurrentExprs(
        pendingMemory.depth,
        std::vector<BoolExpr*>(pendingMemory.width, nullptr));
    std::vector<std::vector<BoolExpr*>> cellNextExprs(
        pendingMemory.depth,
        std::vector<BoolExpr*>(pendingMemory.width, nullptr));
    for (const auto& cellState : pendingMemory.cellStates) {
      const auto varIt = model.inputVarByKey.find(cellState.key);
      if (varIt == model.inputVarByKey.end()) {
        throw std::runtime_error(  // LCOV_EXCL_LINE
            "Missing synthetic SEC variable for memory cell state `" +  // LCOV_EXCL_LINE
            cellState.displayName + "`");  // LCOV_EXCL_LINE
      }
      BoolExpr* next = BoolExpr::Var(varIt->second);
      cellCurrentExprs[cellState.cellIndex][cellState.bitIndex] = next;
      std::vector<ClockedWrite> writes;
      for (size_t portIndex = 0; portIndex < pendingMemory.writePorts.size(); ++portIndex) {
        const auto& exprs = writePortExprs[portIndex];
        if (exprs.disabled) {
          continue;  // LCOV_EXCL_LINE
        }
        std::vector<BoolExpr*> conditions;
        conditions.reserve(2 + exprs.enableExprs.size());
        // LCOV_EXCL_START
        conditions.push_back(buildAddressEqualsExpr(
            exprs.addressExprs, cellState.cellIndex));
        for (auto* enableExpr : exprs.enableExprs) {
        // LCOV_EXCL_STOP
          conditions.push_back(enableExpr);
        }
        if (!exprs.maskExprs.empty()) {
          conditions.push_back(exprs.maskExprs[cellState.bitIndex]);
        }
        BoolExpr* writeCondition = makeAndChain(conditions);
        next = makeIte(
            writeCondition,
            exprs.dataExprs[cellState.bitIndex],
            next);
        const auto& clockTermID = pendingMemory.writePorts[portIndex].clockTermID;
        if (BoolExpr* clock =
                clockTermIDs.size() > 1 && clockTermID.has_value()
                    ? clockOf(*clockTermID)
                    : nullptr) {
          writes.push_back({std::nullopt, clock, writeCondition,
                            exprs.dataExprs[cellState.bitIndex]});
        }
      }
      if (writes.size() == pendingMemory.writePorts.size()) {
        pendingMemory.cellWrites.push_back(std::move(writes));
      }
      if (resetAssertedExpr != nullptr) {
        next = makeIte(resetAssertedExpr, BoolExpr::createFalse(), next);
      }
      if (writeClockExpr != nullptr) {
        pendingMemory.ungatedCellNextExprs.push_back(next);
        next = makeIte(writeClockExpr, next, BoolExpr::Var(varIt->second));
      }
      model.nextStateExprByStateKey.emplace(cellState.key, next);
      cellNextExprs[cellState.cellIndex][cellState.bitIndex] = next;
      if (pendingMemory.asyncResetExpr != nullptr) {
        model.asyncControlByStateKey.emplace(
            cellState.key, AsyncStateControl{pendingMemory.asyncResetExpr,
                                             BoolExpr::createFalse()});
      }
    }

    // The clock, the enable and the reset of each clocked read port, the two
    // last ones as the condition that is true when they act.
    struct ReadRegisterControls {
      BoolExpr* clock = nullptr;
      BoolExpr* enable = nullptr;
      BoolExpr* reset = nullptr;
    };
    std::vector<ReadRegisterControls> readRegisterControls(
        pendingMemory.readPorts.size());
    for (size_t portIndex = 0; portIndex < pendingMemory.readPorts.size();
         ++portIndex) {
      const auto& readPort = pendingMemory.readPorts[portIndex];
      auto& portSkip = readPortSkips[portIndex];
      if (!readPort.clockTermID.has_value() || portSkip.has_value()) {
        continue;
      }
      std::vector<BoolExpr*> built;
      bool complete =
          appendStructuredMemoryExpr(*readPort.clockTermID, built, portSkip);
      for (const auto termID : readPort.enableTermIDs) {
        complete = complete &&
                   appendStructuredMemoryExpr(termID, built, portSkip);
      }
      if (readPort.resetTermID.has_value()) {
        complete = complete && appendStructuredMemoryExpr(
                                   *readPort.resetTermID, built, portSkip);
      }
      if (!complete) {
        continue;  // LCOV_EXCL_LINE
      }
      using ResetMode = naja::NL::SNLDesignModeling::MemoryResetMode;
      auto& controls = readRegisterControls[portIndex];
      controls.clock = built.front();
      for (size_t i = 0; i < readPort.enableTermIDs.size(); ++i) {
        BoolExpr* enable = readPort.enableActiveLow
                               ? BoolExpr::Not(built[1 + i])
                               : built[1 + i];
        controls.enable = controls.enable == nullptr
                              ? enable
                              : BoolExpr::And(controls.enable, enable);
      }
      if (readPort.resetTermID.has_value()) {
        const bool activeLow = readPort.resetMode == ResetMode::AsyncLow ||
                               readPort.resetMode == ResetMode::SyncLow;
        controls.reset = activeLow ? BoolExpr::Not(built.back()) : built.back();
      }
    }

    for (const auto& readOutput : pendingMemory.readOutputs) {
      const auto varIt = model.inputVarByKey.find(readOutput.key);
      if (varIt == model.inputVarByKey.end()) {
        throw std::runtime_error(  // LCOV_EXCL_LINE
            "Missing SEC variable for memory read-output state `" +  // LCOV_EXCL_LINE
            signalKeyToString(readOutput.key) + "`");  // LCOV_EXCL_LINE
      }
      if (readOutput.portIndex < readPortSkips.size() &&
          readPortSkips[readOutput.portIndex].has_value()) {
        markConnectivitySkipped(
            readOutput.key, *readPortSkips[readOutput.portIndex]);
        continue;
      }
      // A clocked read port samples the address at the edge and returns the
      // cell after that edge's write. An asynchronous one returns the addressed
      // cell in the current step: that formula replaces the read-data variable
      // once the transitions are rebuilt, and until then stands in as its update
      // so the cells stay reachable from the observed outputs.
      const auto& cells =
          pendingMemory.asynchronousRead ? cellCurrentExprs : cellNextExprs;
      const auto& addressExprs = readAddressExprs[readOutput.portIndex];
      BoolExpr* next = cells[0][readOutput.bitIndex];
      for (size_t cellIndex = 1; cellIndex < pendingMemory.depth; ++cellIndex) {
        next = makeIte(
            buildAddressEqualsExpr(addressExprs, cellIndex),
            cells[cellIndex][readOutput.bitIndex],
            next);
      }
      if (const auto& readPort = pendingMemory.readPorts[readOutput.portIndex];
          readPort.clockTermID.has_value()) {
        const auto& controls = readRegisterControls[readOutput.portIndex];
        if (controls.clock == nullptr) {
          continue;  // LCOV_EXCL_LINE
        }
        // A clocked read port is a register on the read data. At an edge of
        // the port clock it takes the value its reset gives, else, under its
        // enable, the addressed word as it is before the writes of that edge,
        // and else it keeps its value. A write to the address read at that
        // edge passes its data to a port that reads the new word, and leaves
        // the register as it is on a port that keeps its data on a write.
        using Mode = naja::NL::SNLDesignModeling::MemoryReadPort::Mode;
        using ResetMode = naja::NL::SNLDesignModeling::MemoryResetMode;
        BoolExpr* current = BoolExpr::Var(varIt->second);
        BoolExpr* atEdge = next;
        if (readPort.mode != Mode::ReadFirst) {
          for (const auto& exprs : writePortExprs) {
            if (exprs.disabled) {
              continue;  // LCOV_EXCL_LINE
            }
            std::vector<BoolExpr*> conditions = exprs.enableExprs;
            for (size_t i = 0; i < addressExprs.size(); ++i) {
              conditions.push_back(BoolExpr::Not(
                  BoolExpr::Xor(exprs.addressExprs[i], addressExprs[i])));
            }
            atEdge = makeIte(makeAndChain(conditions),
                             readPort.mode == Mode::WriteFirst
                                 ? exprs.dataExprs[readOutput.bitIndex]
                                 : current,
                             atEdge);
          }
        }
        if (controls.enable != nullptr) {
          atEdge = makeIte(controls.enable, atEdge, current);
        }
        BoolExpr* resetValue =
            readPort.resetValues[readOutput.bitIndex] == '1'
                ? BoolExpr::createTrue()
                : BoolExpr::createFalse();
        const bool asyncReset = readPort.resetMode == ResetMode::AsyncLow ||
                                readPort.resetMode == ResetMode::AsyncHigh;
        if (controls.reset != nullptr && !asyncReset) {
          atEdge = makeIte(controls.reset, resetValue, atEdge);
        }
        pendingMemory.readRegisters.push_back(
            {readOutput.key, readOutput.portIndex, atEdge,
             asyncReset ? controls.reset : nullptr, resetValue});
        // The port clock as built stands in for its edge until the clocks are
        // known, as the write clock does above: clockMemoryReadRegisters then
        // replaces it.
        next = makeIte(controls.clock, atEdge, current);
        if (asyncReset && controls.reset != nullptr) {
          next = makeIte(controls.reset, resetValue, next);
        }
        model.nextStateExprByStateKey.emplace(readOutput.key, next);
        if (const char digit = readPort.initialValues[readOutput.bitIndex];
            digit == '0' || digit == '1') {
          model.initialStateValueByKey.emplace(readOutput.key, digit == '1');
        }
        continue;
      }
      if (pendingMemory.asynchronousRead) {
        model.memoryReadExprByKey.emplace(readOutput.key, next);
      } else if (resetAssertedExpr != nullptr) {
        next = makeIte(resetAssertedExpr, BoolExpr::createFalse(), next);
        if (pendingMemory.asyncResetExpr != nullptr) {
          model.asyncControlByStateKey.emplace(
              readOutput.key, AsyncStateControl{resetAssertedExpr,
                                                BoolExpr::createFalse()});
        }
      }
      model.nextStateExprByStateKey.emplace(readOutput.key, next);
    // LCOV_EXCL_START
    }
  }
}


// LCOV_EXCL_STOP
// A memory cell is written at an edge of its write clock. When that clock is
// gated, `clk & enable` or `!clk & enable`, no edge comes while the enable is
// low and the cell holds, exactly as a register on that clock does through
// getLocalClockEnableExpr. A clock that is no recognized clock event stays
// ungated, as there. The edge itself is not modeled: a cell keeps taking its
// writes on the step, whichever edge its clock uses.
void gateStructuredMemoryWritesByClock(
    const ExtractContext& ctx,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID,
    ClockValueReader& clocks,
    SequentialDesignModel& model,
    std::unordered_map<SignalKey, ClockEvent, SignalKeyHash>& clockEventByCellKey) {
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    if (!pendingMemory.writeClockTermID.has_value() ||
        pendingMemory.ungatedCellNextExprs.size() != pendingMemory.cellStates.size()) {
      continue;
    }
    BoolExpr* clockExpr = outputExprByTerm.at(*pendingMemory.writeClockTermID);
    const auto event =
        classifyClockEventExpression(clockExpr, clockEventByCarrierVarID);
    const auto ownClock = clocks.ownClock(clockExpr, event);
    // An asynchronous reset made from the clock acts at both its values: the
    // clock then stays free in the cells.
    const bool readsClock =
        (pendingMemory.asyncResetExpr == nullptr ||
         !clocks.readsClock(pendingMemory.asyncResetExpr, ownClock)) &&
        std::any_of(pendingMemory.writePinExprs.begin(),
                    pendingMemory.writePinExprs.end(), [&](BoolExpr* expr) {
                      return clocks.readsClock(expr, ownClock);
                    });
    BoolExpr* enable = nullptr;
    if (!pureClockCarrierTermIDs.contains(*pendingMemory.writeClockTermID) &&
        event.has_value() && !clockEventIsUngated(*event)) {
      enable = clocks.read(event->enable, ownClock);
    }
    for (size_t i = 0; i < pendingMemory.cellStates.size(); ++i) {
      const auto& key = pendingMemory.cellStates[i].key;
      if (event.has_value() && !pendingMemory.registeredRead) {
        clockEventByCellKey.emplace(key, *event);
      }
      const auto nextIt = model.nextStateExprByStateKey.find(key);
      if (nextIt == model.nextStateExprByStateKey.end()) {
        continue;  // LCOV_EXCL_LINE
      }
      BoolExpr* ungated = pendingMemory.ungatedCellNextExprs[i];
      if (enable != nullptr) {
        model.gatedClockByStateKey.emplace(
            key, GatedClock{clocks.read(clockExpr, std::nullopt),
                            clocks.read(ungated, std::nullopt)});
      }
      if (readsClock) {
        ungated = clocks.read(ungated, ownClock);
      }
      nextIt->second = enable == nullptr
          ? ungated
          : makeIte(enable, ungated, BoolExpr::Var(model.inputVarByKey.at(key)));
    }
  }
}

// With the clocks as signals a memory cell is written as a register is: it
// takes its next value at an edge of its clock and keeps its own otherwise
// (Ganai and Gupta, "Efficient BMC for Multi-Clock Systems with Clocked
// Specifications", ASP-DAC 2007, section III.A; for a memory: Velev, Bryant
// and Jain, "Efficient modeling of memory arrays in symbolic simulation", CAV
// 1997, section 4, where a port writes on the rising edge of its enable
// signal). A cell that several clocks
// write takes the data of each port at the edges of the clock of that port
// (IEEE 1800-2017, 9.4.2; FIRRTL specification, "Memory Instances", "Write
// Ports": each port has a clock, an enable and an address of its own).
void clockMemoryCellsBySignal(
    const ExtractContext& ctx,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID,
    ClockValueReader& clocks,
    SequentialDesignModel& model) {
  // The clock input whose edge a clock pin follows, without a gate.
  const auto inputEdge = [&](naja::DNL::DNLID termID, BoolExpr* clockExpr) {
    auto event =
        classifyClockEventExpression(clockExpr, clockEventByCarrierVarID);
    if (event.has_value() && !clockEventIsUngated(*event) &&
        !pureClockCarrierTermIDs.contains(termID)) {
      event.reset();
    }
    return event;
  };
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    if (!pendingMemory.asynchronousRead || pendingMemory.writeClockMissing ||
        pendingMemory.writeClockTermIDs.empty()) {
      continue;
    }
    if (pendingMemory.writeClockTermIDs.size() == 1) {
      const auto clockTermID = pendingMemory.writeClockTermIDs.front();
      const auto clockIt = outputExprByTerm.find(clockTermID);
      if (clockIt == outputExprByTerm.end() || clockIt->second == nullptr ||
          !clockIt->second->isValid()) {
        continue;  // LCOV_EXCL_LINE
      }
      const auto event = inputEdge(clockTermID, clockIt->second);
      for (const auto& cell : pendingMemory.cellStates) {
        const auto nextIt = model.nextStateExprByStateKey.find(cell.key);
        if (nextIt == model.nextStateExprByStateKey.end()) {
          continue;  // LCOV_EXCL_LINE
        }
        if (event.has_value()) {
          model.clockEventByStateKey.emplace(cell.key, *event);
        } else {
          model.clockExprByStateKey.emplace(cell.key, clockIt->second);
        }
      }
      continue;
    }
    using ResetMode = naja::NL::SNLDesignModeling::MemoryResetMode;
    if (pendingMemory.resetMode == ResetMode::SyncLow ||
        pendingMemory.resetMode == ResetMode::SyncHigh ||
        pendingMemory.cellWrites.size() != pendingMemory.cellStates.size()) {
      continue;
    }
    std::vector<ClockedWrite> ports;
    for (size_t i = 0; i < pendingMemory.writePorts.size(); ++i) {
      ClockedWrite port;
      BoolExpr* pin = pendingMemory.cellWrites.front()[i].pin;
      port.event = inputEdge(*pendingMemory.writePorts[i].clockTermID, pin);
      port.pin = clocks.read(pin, std::nullopt);
      ports.push_back(port);
    }
    for (size_t cell = 0; cell < pendingMemory.cellStates.size(); ++cell) {
      auto writes = pendingMemory.cellWrites[cell];
      for (size_t i = 0; i < writes.size(); ++i) {
        writes[i].event = ports[i].event;
        writes[i].pin = ports[i].pin;
        writes[i].condition = clocks.read(writes[i].condition, std::nullopt);
        writes[i].data = clocks.read(writes[i].data, std::nullopt);
      }
      model.writesByMemoryCell.emplace(pendingMemory.cellStates[cell].key,
                                       std::move(writes));
    }
  }
}

// The data of a clocked read port is a register like any other. At an edge of
// the port clock it takes the value built with the cells, and without one it
// keeps its value; an asynchronous reset acts in both. Its clock is read as
// the clock of a flip-flop is, a gate on it being an enable, and a clock that
// is no recognized clock event stays with the register as an expression.
// Registers and memories are both state with a next value (Niemetz, Preiner,
// Wolf and Biere, "Btor2, BtorMC and Boolector 3.0", CAV 2018, section 2).
void clockMemoryReadRegisters(
    const ExtractContext& ctx,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_set<naja::DNL::DNLID>& pureClockCarrierTermIDs,
    const std::unordered_map<size_t, ClockEvent>& clockEventByCarrierVarID,
    ClockValueReader& clocks,
    SequentialDesignModel& model,
    std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash>& holdExprByKey) {
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    for (const auto& reg : pendingMemory.readRegisters) {
      const auto nextIt = model.nextStateExprByStateKey.find(reg.key);
      const auto varIt = model.inputVarByKey.find(reg.key);
      if (nextIt == model.nextStateExprByStateKey.end() ||
          varIt == model.inputVarByKey.end()) {
        continue;  // LCOV_EXCL_LINE
      }
      const auto clockTermID =
          *pendingMemory.readPorts[reg.portIndex].clockTermID;
      const auto clockIt = outputExprByTerm.find(clockTermID);
      if (clockIt == outputExprByTerm.end() || clockIt->second == nullptr) {
        continue;  // LCOV_EXCL_LINE
      }
      BoolExpr* clockExpr = clockIt->second;
      BoolExpr* current = BoolExpr::Var(varIt->second);
      const auto event =
          classifyClockEventExpression(clockExpr, clockEventByCarrierVarID);
      const auto ownClock = clocks.ownClock(clockExpr, event);
      BoolExpr* next = clocks.read(reg.atEdge, ownClock);
      if (event.has_value()) {
        if (!pureClockCarrierTermIDs.contains(clockTermID) &&
            !clockEventIsUngated(*event)) {
          next = makeIte(clocks.read(event->enable, ownClock), next, current);
          model.gatedClockByStateKey.emplace(
              reg.key, GatedClock{clocks.read(clockExpr, std::nullopt),
                                  clocks.read(reg.atEdge, std::nullopt)});
        }
        model.clockEventByStateKey.emplace(reg.key, *event);
      } else {
        model.unclassifiedClocks.push_back(clockExpr);
        model.clockExprByStateKey.emplace(reg.key, clockExpr);
      }
      BoolExpr* hold = current;
      if (reg.asyncReset != nullptr) {
        next = makeIte(reg.asyncReset, reg.resetValue, next);
        hold = makeIte(reg.asyncReset, reg.resetValue, current);
        model.asyncControlByStateKey.emplace(
            reg.key, AsyncStateControl{reg.asyncReset, reg.resetValue});
      }
      nextIt->second = next;
      holdExprByKey.emplace(reg.key, hold);
    }
  }
}

void materializeTopObservedOutputs(
    const std::unordered_map<naja::DNL::DNLID, SignalKey>& topOutputKeyByTerm,
    // LCOV_EXCL_STOP
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    const std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>& skippedOutputsByTerm,
    SequentialDesignModel& model) {
  for (const auto& [termID, key] : topOutputKeyByTerm) {
    const auto existingSkip = model.connectivitySkipInfoByKey.find(key);
    if (existingSkip != model.connectivitySkipInfoByKey.end() &&
        existingSkip->second.origin == ConnectivitySkipOrigin::OpaqueInternal) {
      continue;
    }
    auto exprIt = outputExprByTerm.find(termID);
    if (exprIt != outputExprByTerm.end()) {
      model.observedOutputExprByKey.emplace(key, exprIt->second);
      continue;
    }

    auto skippedIt = skippedOutputsByTerm.find(termID);  // LCOV_EXCL_LINE
    if (skippedIt != skippedOutputsByTerm.end()) {  // LCOV_EXCL_LINE
      if (auto skipInfo = getConnectivitySkipInfo(skippedIt->second);  // LCOV_EXCL_LINE
          skipInfo.has_value()) {  // LCOV_EXCL_LINE
        model.connectivitySkipInfoByKey.emplace(key, *skipInfo);  // LCOV_EXCL_LINE
        continue;  // LCOV_EXCL_LINE
      }
      model.unsupportedReasons.push_back(  // LCOV_EXCL_LINE
          "Unsupported observed output cone for `" + signalKeyToString(key) +  // LCOV_EXCL_LINE
          "`: " + skippedIt->second.detail);  // LCOV_EXCL_LINE
      continue;  // LCOV_EXCL_LINE
    }

    model.unsupportedReasons.push_back(  // LCOV_EXCL_LINE
        "Missing observed output expression for `" + signalKeyToString(key) + "`");  // LCOV_EXCL_LINE
  }
}

// LCOV_EXCL_START


// LCOV_EXCL_STOP
struct RebuiltTransitionArtifacts {
  std::unordered_set<SignalKey, SignalKeyHash> requiredStateKeys;
  // Latches open when all their readers sample: their state variable is
  // replaced by this data-input formula and removed from the state. These are
  // the latches open while the clock is low, read by the positive-edge state,
  // and those open while the clock is high that only falling-edge state reads.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> transparentLatchExprByKey;
  // Latches whose enable is data logic rather than a clock phase: state with
  // next value `enable ? data : q`, and readers see that value, so the latch
  // is transparent within the step (the synchronous latch model).
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> dataLatchExprByKey;
  // Those of them open only while the clock is low, with a gated enable
  // `!clk & g` or read by state on the falling edge: they hold through the
  // high phase, so negative-phase readers see their next value, supplied by
  // the phase composition, instead.
  std::unordered_set<SignalKey, SignalKeyHash> lowPhaseLatchKeys;
  // The value of each data-enabled latch as negative-phase readers see it.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> fallingEdgeLatchExprByKey;
  // For each register and output, the clocks of the latches open while the
  // clock is low that it reads, also through other latches and memory reads.
  // The formula that stands for such a latch does not show them.
  std::unordered_map<SignalKey, std::set<SignalKey, SignalKeyLess>, SignalKeyHash>
      latchDomainsByReader;
  // The same for state that no domain and phase tell the edge of, without the
  // latches on the clock of its rising edge.
  std::unordered_map<SignalKey, std::set<SignalKey, SignalKeyLess>, SignalKeyHash>
      latchDomainsReadOffClock;
  // Value of each flip-flop in a step where its clock has no edge: its
  // asynchronous clear or preset value when one is active, otherwise its
  // current value.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> holdExprByKey;
  // Cells of the memories with a read port that has a clock, an enable or a
  // reset, which the model reads without them.
  std::unordered_set<SignalKey, SignalKeyHash> registeredReadMemoryCellKeys;
  // For each memory, in the order of the context: the clock input of each
  // write clock, and none for a write clock that is not a clock input.
  std::vector<std::vector<std::optional<SignalKey>>> memoryWriteClocks;
  // Per memory, whether its write ports are on one clock, but on different
  // edges of it or behind different gates.
  std::vector<bool> memoryOnSeveralEdges;
};

// A clear or preset whose cone folds to constant false, for example a pin
// tied to its inactive level, can never fire.
bool latchControlMayFire(
    const PendingTransition& pending,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  const auto mayFire = [&](const auto& control) {
    return control.has_value() &&
           buildSequentialModelExpr(
               *control, pending, termDNLID2varID, outputExprByTerm) !=
               BoolExpr::createFalse();
  };
  return mayFire(pending.sequentialState->clear) ||
         mayFire(pending.sequentialState->preset);
}

// Phase abstraction (Hasteer, Mathur, Banerjee, ACM TODAES 1998, sec. 3.1) for
// a latch whose enable is one phase of a clock: a latch is a register
// triggered at its closing edge, and the latches of one phase become
// transparent. The enable's clock event says when the latch opens: at the
// positive edge it closes at the falling edge and becomes negative-phase
// state; at the negative edge it is open when the positive-edge state samples
// and becomes a wire carrying its data input. A latch open while the clock is
// high that only falling-edge state reads becomes a wire as well, once its
// readers are known (the reader-edge rule in rebuildRequiredStateTransitions).
// A latch reading another latch is left opaque: the published method assumes
// alternating phases and does not reduce such chains.
std::optional<std::string> getLatchAbstractionUnsupportedReason(
    const PendingTransition& pending,
    const std::optional<ClockEvent>& clockEvent,
    BoolExpr* nextStateExpr,
    const std::unordered_set<size_t>& latchStateVarIDs,
    const SequentialDesignModel& model,
    const std::vector<size_t>& termDNLID2varID,
    const std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm) {
  if (!clockEvent.has_value()) {
    return "latch enable does not resolve to one phase of a clock";
  }
  // A dead clear or preset leaves a plain latch and the abstraction applies
  // unchanged.
  if (latchControlMayFire(pending, termDNLID2varID, outputExprByTerm)) {
    return "latch with clear or preset is not supported";
  }
  const auto ownVarIt = model.inputVarByKey.find(pending.stateKey);
  for (const auto varID : nextStateExpr->getSupportVars()) {
    if ((ownVarIt == model.inputVarByKey.end() || varID != ownVarIt->second) &&
        latchStateVarIDs.find(varID) != latchStateVarIDs.end()) {
      return "latch data input reads another latch; cascaded latches are not "
             "reduced";
    }
  }
  return std::nullopt;
}

// Wire half of the latch abstraction: substitute each transparent latch by its
// data-input formula everywhere and drop it from the state.
void substituteTransparentLatches(
    const RebuiltTransitionArtifacts& artifacts,
    SequentialDesignModel& model) {
  const auto& latches = artifacts.transparentLatchExprByKey;
  if (latches.empty()) {
    return;
  }
  std::unordered_map<size_t, BoolExpr*> replacements;
  for (const auto& [key, expr] : latches) {
    if (const auto varIt = model.inputVarByKey.find(key);
        varIt != model.inputVarByKey.end()) {
      replacements.emplace(varIt->second, expr);
    }
  }
  if (replacements.empty()) {
    return;  // LCOV_EXCL_LINE: every abstracted latch has a state variable
  }
  for (auto& [key, expr] : model.nextStateExprByStateKey) {
    if (latches.find(key) == latches.end()) {
      expr = substituteBoolExprVariableExpressions(expr, replacements);
    }
  }
  for (auto& [key, expr] : model.observedOutputExprByKey) {
    expr = substituteBoolExprVariableExpressions(expr, replacements);
  }
  for (auto& [key, expr] : model.memoryReadExprByKey) {
    expr = substituteBoolExprVariableExpressions(expr, replacements);
  }
  for (const auto& [key, _] : latches) {
    std::erase(model.stateBits, key);
    model.inputVarByKey.erase(key);
    model.nextStateExprByStateKey.erase(key);
    model.clockEventByStateKey.erase(key);
    model.initialStateValueByKey.erase(key);
    model.displayNameByKey.erase(key);
  }
}

// Replace asynchronous memory read data by its formula everywhere and drop it
// from the state. A memory can be addressed by another memory's read data, so
// the formulas are resolved in dependency order. A combinational loop through
// read ports has no order and is reported as unsupported.
void substituteMemoryReads(
    SequentialDesignModel& model,
    std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash>& holds,
    bool clockLevels) {
  // Read data outside the observed cones has no variable left after filtering.
  std::unordered_map<size_t, BoolExpr*> formulas;
  for (const auto& [key, expr] : model.memoryReadExprByKey) {
    if (const auto varIt = model.inputVarByKey.find(key);
        varIt != model.inputVarByKey.end()) {
      formulas.emplace(varIt->second, expr);
    }
  }
  std::unordered_set<size_t> resolving;
  std::unordered_set<size_t> resolved;
  const std::function<bool(size_t)> resolve = [&](size_t varID) {
    // What was met before is done, or reads itself.
    if (resolved.count(varID) != 0) {
      return true;
    }
    if (!resolving.insert(varID).second) {
      return false;
    }
    BoolExpr*& expr = formulas.at(varID);
    std::unordered_map<size_t, BoolExpr*> reads;
    for (const auto support : expr->getSupportVars()) {
      const auto readIt = formulas.find(support);
      if (readIt != formulas.end()) {
        if (!resolve(support)) {
          return false;
        }
        reads.emplace(support, readIt->second);
      }
    }
    if (!reads.empty()) {
      expr = substituteBoolExprVariableExpressions(expr, reads);
    }
    resolved.insert(varID);
    return true;
  };
  std::vector<size_t> loops;
  for (const auto& [varID, _] : formulas) {
    if (!resolve(varID)) {
      if (!clockLevels) {
        model.unsupportedReasons.push_back(
            "Combinational loop through a memory read port");
        return;
      }
      loops.push_back(varID);
    }
  }
  // Read data that reads itself keeps its variable, which marks what reads it.
  for (const size_t varID : loops) {
    formulas.erase(varID);
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  for (auto& [key, expr] : model.nextStateExprByStateKey) {
    if (model.memoryReadExprByKey.find(key) == model.memoryReadExprByKey.end()) {
      expr = substituteBoolExprVariableExpressions(expr, formulas, memo);
    }
  }
  for (auto& [key, expr] : model.observedOutputExprByKey) {
    expr = substituteBoolExprVariableExpressions(expr, formulas, memo);
  }
  for (auto& [key, expr] : holds) {
    expr = substituteBoolExprVariableExpressions(expr, formulas, memo);
  }
  for (auto& [key, control] : model.asyncControlByStateKey) {
    for (BoolExpr** expr : {&control.active, &control.value}) {
      *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
    }
  }
  for (auto& [key, clock] : model.gatedClockByStateKey) {
    for (BoolExpr** expr : {&clock.pin, &clock.data}) {
      *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
    }
  }
  for (auto& [var, latch] : model.latchByVar) {
    for (BoolExpr** expr : {&latch.active, &latch.value}) {
      *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
    }
  }
  for (auto& [key, update] : model.regionUpdateByStateKey) {
    for (BoolExpr** expr : {&update.gate, &update.condition, &update.data}) {
      if (*expr != nullptr) {
        *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
      }
    }
  }
  for (auto& [key, clock] : model.clockExprByStateKey) {
    clock = substituteBoolExprVariableExpressions(clock, formulas, memo);
  }
  for (auto& [key, writes] : model.writesByMemoryCell) {
    for (auto& write : writes) {
      for (BoolExpr** expr : {&write.pin, &write.condition, &write.data}) {
        *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
      }
    }
  }
  for (auto& [key, pins] : model.pinsByStateKey) {
    for (BoolExpr** expr : {&pins.clock, &pins.data, &pins.clear, &pins.preset}) {
      if (*expr != nullptr) {
        *expr = substituteBoolExprVariableExpressions(*expr, formulas, memo);
      }
    }
  }
  for (const auto& [key, _] : model.memoryReadExprByKey) {
    if (const auto varIt = model.inputVarByKey.find(key);
        varIt != model.inputVarByKey.end() &&
        std::find(loops.begin(), loops.end(), varIt->second) != loops.end()) {
      model.connectivitySkipInfoByKey.emplace(
          key, ConnectivitySkipInfo{ConnectivitySkipOrigin::LogicalLoop,
                                    "Its value in a step depends on itself"});
      continue;
    }
    std::erase(model.stateBits, key);
    model.inputVarByKey.erase(key);
    model.nextStateExprByStateKey.erase(key);
    model.clockEventByStateKey.erase(key);
    model.initialStateValueByKey.erase(key);
    model.displayNameByKey.erase(key);
  }
}

// Readers of a data-enabled latch see its value for the current step rather
// than the stored one; the latch itself stays in the state.
void substituteDataEnabledLatches(
    const RebuiltTransitionArtifacts& artifacts,
    SequentialDesignModel& model) {
  const auto& latches = artifacts.dataLatchExprByKey;
  if (latches.empty()) {
    return;
  }
  std::unordered_map<size_t, BoolExpr*> replacements;
  // Negative-phase readers see a latch open only while the clock is low as it
  // was held through the high phase: its next value, which the phase
  // composition supplies, so it is not rewritten for them.
  std::unordered_map<size_t, BoolExpr*> negativePhaseReplacements;
  for (const auto& [key, expr] : latches) {
    if (const auto varIt = model.inputVarByKey.find(key);
        varIt != model.inputVarByKey.end()) {
      replacements.emplace(varIt->second, expr);
      if (!artifacts.lowPhaseLatchKeys.contains(key)) {
        negativePhaseReplacements.emplace(
            varIt->second, artifacts.fallingEdgeLatchExprByKey.at(key));
      }
    }
  }
  if (replacements.empty()) {
    return;  // LCOV_EXCL_LINE: every data-enabled latch has a state variable
  }
  // One memo per replacement set: the readers share most of their logic.
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  std::unordered_map<BoolExpr*, BoolExpr*> negativePhaseMemo;
  size_t rewritten = 0;
  for (auto& [key, expr] : model.nextStateExprByStateKey) {
    if (latches.find(key) == latches.end()) {
      const auto eventIt = model.clockEventByStateKey.find(key);
      const bool negativePhase = eventIt != model.clockEventByStateKey.end() &&
                                 eventIt->second.phase == ClockPhase::Neg;
      BoolExpr* substituted = expr;
      if (!negativePhase) {
        substituted =
            substituteBoolExprVariableExpressions(expr, replacements, memo);
      } else if (!negativePhaseReplacements.empty()) {
        substituted = substituteBoolExprVariableExpressions(
            expr, negativePhaseReplacements, negativePhaseMemo);
      }
      rewritten += substituted != expr ? 1 : 0;
      expr = substituted;
    }
  }
  for (auto& [key, expr] : model.observedOutputExprByKey) {
    BoolExpr* substituted =
        substituteBoolExprVariableExpressions(expr, replacements, memo);
    rewritten += substituted != expr ? 1 : 0;
    expr = substituted;
  }
  for (auto& [key, expr] : model.memoryReadExprByKey) {
    expr = substituteBoolExprVariableExpressions(expr, replacements, memo);
  }
  if (std::getenv("KEPLER_SEC_DIAG") != nullptr) {
    fprintf(stderr, "SEC diag: data-enabled latches=%zu rewritten_readers=%zu\n",
            latches.size(), rewritten);
    fflush(stderr);
  }
  std::erase_if(model.complementedStateRelations, [&](const auto& relation) {
    return latches.find(relation.primaryKey) != latches.end() ||
           latches.find(relation.complementedKey) != latches.end();
  });
  if (std::getenv("KEPLER_SEC_DIAG") != nullptr) {
    size_t staleReferences = 0;
    const auto count = [&](BoolExpr* expr) {
      if (expr == nullptr) {
        return;  // LCOV_EXCL_LINE
      }
      for (const auto varID : expr->getSupportVars()) {
        staleReferences += replacements.find(varID) != replacements.end() ? 1 : 0;
      }
    };
    for (const auto& [_, expr] : model.nextStateExprByStateKey) {
      count(expr);
    }
    for (const auto& [_, expr] : model.observedOutputExprByKey) {
      count(expr);
    }
    fprintf(stderr, "SEC diag: latch abstraction wires=%zu stale_references=%zu\n",
            replacements.size(), staleReferences);
    fflush(stderr);
  }
}

template <typename EnqueueStateKey>
void enqueueStateDependenciesFromFormula(
    BoolExpr* expr,
    const std::unordered_set<size_t>& requiredStateVarIDs,
    std::vector<const BoolExpr*>& stack,
    std::unordered_set<const BoolExpr*>& scannedDependencyNodes,
    EnqueueStateKey&& enqueueStateVarID) {
  if (expr == nullptr || !expr->isValid()) {
    return;  // LCOV_EXCL_LINE
  }

  // This frontier walk only needs to know whether a shared subtree has ever
  // exposed a required state variable. Once a subtree is scanned, every state
  // variable reachable under it has already been enqueued, so revisiting that
  // subtree for later roots would be pure duplicate work.
  stack.clear();
  stack.push_back(expr);
  // LCOV_EXCL_START
  while (!stack.empty()) {
  // LCOV_EXCL_STOP
    const BoolExpr* node = stack.back();
    // LCOV_EXCL_START
    stack.pop_back();
    // LCOV_EXCL_STOP
    if (node == nullptr) {
      continue;  // LCOV_EXCL_LINE
    }
    if (!scannedDependencyNodes.insert(node).second) {
      continue;
    }

    switch (node->getOp()) {
      case Op::VAR:
        if (requiredStateVarIDs.find(node->getId()) != requiredStateVarIDs.end()) {
          enqueueStateVarID(node->getId());
        }
        break;
      case Op::NOT:
        stack.push_back(node->getLeft());
        break;
      case Op::AND:
      case Op::OR:
      case Op::XOR:
        stack.push_back(node->getLeft());
        stack.push_back(node->getRight());
        break;
      case Op::NONE:  // LCOV_EXCL_LINE
      default:
        break;  // LCOV_EXCL_LINE
    }
  }
}

// LCOV_EXCL_START

RebuiltTransitionArtifacts rebuildRequiredStateTransitions(
    // LCOV_EXCL_STOP
    ExtractContext& ctx, SequentialDesignModel& model,
    // LCOV_EXCL_START
    std::vector<naja::DNL::DNLID>& builderInputs,
    std::vector<naja::DNL::DNLID>& builderOutputs,
    std::vector<size_t>& termDNLID2varID,
    std::unordered_map<naja::DNL::DNLID, BoolExpr*>& outputExprByTerm,
    // LCOV_EXCL_STOP
    std::unordered_map<naja::DNL::DNLID, BuilderSkippedOutputInfo>&
        skippedOutputsByTerm,
    bool stepIsClockCycle) {
  // LCOV_EXCL_START
  RebuiltTransitionArtifacts artifacts;
  auto markConnectivitySkippedState = [&](const SignalKey& key,
                                          const ConnectivitySkipInfo& info) {
    model.connectivitySkipInfoByKey.insert_or_assign(key, info);
  };
  auto markOpaqueState = [&](const PendingTransition& pending,
                             const std::string& reason) {
    const auto info = makeOpaqueInternalSkip(
        ctx.dnl->getDNLTerminalFromID(pending.stateTermID), reason);
    markConnectivitySkippedState(pending.stateKey, info);
    for (const auto& key : pending.complementedStateKeys) {
      markConnectivitySkippedState(key, info);
    }
  };

  std::unordered_map<size_t, SignalKey> requiredStateKeyByVarID;
  requiredStateKeyByVarID.reserve(model.stateBits.size());
  std::unordered_set<size_t> requiredStateVarIDs;
  requiredStateVarIDs.reserve(model.stateBits.size());
  for (const auto& key : model.stateBits) {
    const auto varIt = model.inputVarByKey.find(key);
    if (varIt == model.inputVarByKey.end()) {
      continue; // LCOV_EXCL_LINE
    }
    requiredStateKeyByVarID.emplace(varIt->second, key);
    requiredStateVarIDs.insert(varIt->second);
  }

  std::unordered_set<size_t> latchStateVarIDs;
  for (const auto& pending : ctx.pendingTransitions) {
    if (!pending.isLatch) {
      continue;
    }
    for (const auto& key : pending.complementedStateKeys) {
      if (const auto varIt = model.inputVarByKey.find(key);
          varIt != model.inputVarByKey.end()) {
        latchStateVarIDs.insert(varIt->second);
      }
    }
    if (const auto varIt = model.inputVarByKey.find(pending.stateKey);
        varIt != model.inputVarByKey.end()) {
      latchStateVarIDs.insert(varIt->second);
    }
  }

  std::unordered_map<SignalKey, size_t, SignalKeyHash> pendingIndexByStateKey;
  pendingIndexByStateKey.reserve(ctx.pendingTransitions.size() * 2);
  for (size_t pendingIndex = 0; pendingIndex < ctx.pendingTransitions.size();
       ++pendingIndex) {
    const auto& pending = ctx.pendingTransitions[pendingIndex];
    pendingIndexByStateKey.emplace(pending.stateKey, pendingIndex);
    for (const auto& complementedKey : pending.complementedStateKeys) {
      pendingIndexByStateKey.emplace(complementedKey, pendingIndex);
    }
  }

  std::unordered_set<size_t> requiredPendingIndexes;
  std::unordered_set<naja::DNL::DNLID> materializedOutputTerms;
  std::unordered_set<size_t> topClockCarrierVarIDs;
  // DNL connectivity and cell identities are immutable during extraction.
  // Classify the structural clock tree once, then only apply variable mappings
  // that become available as the dependency frontier is materialized.
  if (ctx.pureClockCarrierStructure == nullptr) {
    ctx.pureClockCarrierStructure =
        std::make_unique<PureClockCarrierStructureIndex>(
            ctx.dnl, ctx.boundary, ctx.clockInputs);
  }
  const auto& pureClockCarrierStructure = *ctx.pureClockCarrierStructure;
  model.edgeClockInputs = pureClockCarrierStructure.edgeClockInputs();
  model.latchEnableInputs = pureClockCarrierStructure.latchEnableInputs();
  std::unordered_set<naja::DNL::DNLID> pureClockCarrierTermIDs(
      pureClockCarrierStructure.pureClockCarrierTermIDs().begin(),
      pureClockCarrierStructure.pureClockCarrierTermIDs().end());
  if (ctx.secDiagEnabled) {
    std::fprintf(
        stderr,
        "SEC diag: extract(%s) immutable clock structure indexed terms=%zu "
        "pure_terms=%zu\n",
        ctx.topName.c_str(), ctx.dnl == nullptr ? 0 : ctx.dnl->getNBterms(),
        pureClockCarrierTermIDs.size());
    std::fflush(stderr);
  }
  std::unordered_map<size_t, ClockEvent> clockEventByCarrierVarID;
  ClockValueReader clockValues(model, topClockCarrierVarIDs,
                               clockEventByCarrierVarID);
  std::unordered_map<SignalKey, const PendingTransition*, SignalKeyHash>
      dataLatchPendingByKey;
  // Latches open while the clock is high, kept as negative-phase state until
  // the edge their readers sample on is known.
  std::unordered_map<SignalKey, const PendingTransition*, SignalKeyHash>
      highPhaseLatchPendingByKey;
  // Latches open while the clock is low without a gate, a wire until the edge
  // their readers sample on is known.
  std::unordered_map<SignalKey, const PendingTransition*, SignalKeyHash>
      lowPhaseLatchPendingByKey;
  materializedOutputTerms.reserve(outputExprByTerm.size());
  for (const auto& [termID, _] : outputExprByTerm) {
    materializedOutputTerms.insert(termID);
  }
  const std::unordered_set<size_t> structuralTopClockVarIDs =
      pureClockCarrierStructure.topClockVarIDs(model);
  const bool hasTopClock = !structuralTopClockVarIDs.empty() ||
                           !collectTopClockCarrierVarIDs(model).empty();
  auto refreshClockCarrierVarIDs = [&]() {
    const size_t eventsBefore = clockEventByCarrierVarID.size();
    size_t addedTop = 0;
    for (const auto varID : collectTopClockCarrierVarIDs(model)) {
      if (topClockCarrierVarIDs.insert(varID).second) {
        ++addedTop;
      }
    }
    for (const auto varID : structuralTopClockVarIDs) {
      if (topClockCarrierVarIDs.insert(varID).second) {
        ++addedTop;
      }
    }
    const size_t addedBoundary =
        expandClockCarrierVarIDsFromBoundaryNames(model, topClockCarrierVarIDs);
    // clkbuf/clknet names only mark a clock tree when a top clock exists;
    // without one they would promote carriers in this design alone.
    const size_t addedTermNames =
        hasTopClock ? expandClockCarrierVarIDsFromTermNames(
                          ctx.dnl, termDNLID2varID, topClockCarrierVarIDs,
                          ctx.boundary)
                    : 0;
    const size_t addedStructure =
        pureClockCarrierStructure.addMappedCarrierVarIDs(model, termDNLID2varID,
                                                         topClockCarrierVarIDs);
    const size_t addedPureExprs =
        expandClockCarrierVarIDsFromPureClockTermExprs(
            pureClockCarrierTermIDs, outputExprByTerm, topClockCarrierVarIDs);
    seedTopClockCarrierEvents(model, topClockCarrierVarIDs,
                              structuralTopClockVarIDs,
                              clockEventByCarrierVarID);
    const size_t addedMaterialized =
        expandClockCarrierVarIDsFromMaterializedTerms(termDNLID2varID,
                                                      outputExprByTerm,
                                                      // LCOV_EXCL_STOP
                                                      topClockCarrierVarIDs,
                                                      // LCOV_EXCL_START
                                                      clockEventByCarrierVarID);
    // LCOV_EXCL_STOP
    const size_t added = addedTop + addedBoundary + addedTermNames +
                         addedStructure + addedPureExprs + addedMaterialized;
    if (added != 0 ||
        clockEventByCarrierVarID.size() != eventsBefore) {
      clockValues.clear();
    }
    if (std::getenv("KEPLER_SEC_CLOCK_GATE_DIAG") != nullptr) {
      std::fprintf( // LCOV_EXCL_LINE
          stderr,   // LCOV_EXCL_LINE
          "SEC diag: clock carriers top=%zu boundary=%zu term_names=%zu "
          "structure=%zu pure_exprs=%zu materialized=%zu total=%zu "
          "pure_terms=%zu\n",
          addedTop,                        // LCOV_EXCL_LINE
          addedBoundary,                   // LCOV_EXCL_LINE
          addedTermNames,                  // LCOV_EXCL_LINE
          addedStructure,                  // LCOV_EXCL_LINE
          addedPureExprs,                  // LCOV_EXCL_LINE
          addedMaterialized,               // LCOV_EXCL_LINE
          topClockCarrierVarIDs.size(),    // LCOV_EXCL_LINE
          pureClockCarrierTermIDs.size()); // LCOV_EXCL_LINE
      std::fflush(stderr);                 // LCOV_EXCL_LINE
    } // LCOV_EXCL_LINE
    return added;
  }; // LCOV_EXCL_LINE
  // LCOV_EXCL_START
  refreshClockCarrierVarIDs();
  // LCOV_EXCL_STOP
  std::deque<size_t> pendingWorkQueue;
  std::deque<SignalKey> stateDependencyWorkQueue;
  std::unordered_set<SignalKey, SignalKeyHash> expandedStateDependencies;
  std::vector<const BoolExpr*> dependencyWalkStack;
  std::unordered_set<const BoolExpr*> scannedDependencyNodes;
  scannedDependencyNodes.reserve(
      std::max<size_t>(1024, outputExprByTerm.size() * 16));
  std::unordered_set<size_t> enqueuedStateVarIDs;
  enqueuedStateVarIDs.reserve(requiredStateVarIDs.size());
  auto enqueueRequiredStateKey = [&](const SignalKey& key) {
    if (!artifacts.requiredStateKeys.insert(key).second) {
      return;
    }
    stateDependencyWorkQueue.push_back(key);
    const auto pendingIt = pendingIndexByStateKey.find(key);
    if (pendingIt != pendingIndexByStateKey.end() &&
        requiredPendingIndexes.insert(pendingIt->second).second) {
      pendingWorkQueue.push_back(pendingIt->second);
    }
  };
  // The clock pin as built, of a register with a gate or of a latch.
  const auto recordClockPin = [&](const SignalKey& key, const GatedClock& clock,
                                  bool isLatch) {
    if (!isLatch) {
      model.gatedClockByStateKey.emplace(key, clock);
    } else if (const auto varIt = model.inputVarByKey.find(key);
               varIt != model.inputVarByKey.end()) {
      model.latchByVar.emplace(varIt->second,
                               AsyncStateControl{clock.pin, clock.data});
    }
  };
  auto enqueueRequiredStateVarID = [&](size_t varID) {
    if (!enqueuedStateVarIDs.insert(varID).second) {
      return;
    }
    const auto stateIt = requiredStateKeyByVarID.find(varID);
    if (stateIt != requiredStateKeyByVarID.end()) {
      enqueueRequiredStateKey(stateIt->second);
    }
  };
  auto enqueueStateDependenciesFromExpr = [&](BoolExpr* expr) {
    if (expr == nullptr || !expr->isValid()) {
      return;
    }
    enqueueStateDependenciesFromFormula(
        expr, requiredStateVarIDs, dependencyWalkStack, scannedDependencyNodes,
        enqueueRequiredStateVarID);
  };

  constexpr size_t kMaxCompleteStateFrontierForStartupMatching = 5000;
  if (!ctx.hasOpaqueInternalTerminals &&
      model.stateBits.size() <= kMaxCompleteStateFrontierForStartupMatching) {
    for (const auto& key : model.stateBits) {
      enqueueRequiredStateKey(key);
    }
  }

  for (const auto& [_, expr] : model.observedOutputExprByKey) {
    enqueueStateDependenciesFromExpr(expr);
  }

  // With the clocks as signals a memory cell also reads its clock pins.
  std::unordered_map<SignalKey, const PendingMemoryInstance*, SignalKeyHash>
      memoryOfCell;
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    for (const auto& cell : pendingMemory.cellStates) {
      if (!stepIsClockCycle) {
        memoryOfCell.emplace(cell.key, &pendingMemory);
      }
    }
  }

  while (!stateDependencyWorkQueue.empty() || !pendingWorkQueue.empty()) {
    while (!stateDependencyWorkQueue.empty()) {
      const SignalKey key = stateDependencyWorkQueue.front();
      stateDependencyWorkQueue.pop_front();
      const auto nextStateIt = model.nextStateExprByStateKey.find(key);
      if (nextStateIt == model.nextStateExprByStateKey.end()) {
        continue;
      }
      if (!expandedStateDependencies.insert(key).second) {
        continue; // LCOV_EXCL_LINE
      }
      enqueueStateDependenciesFromExpr(nextStateIt->second);
      if (const auto pins = model.pinsByStateKey.find(key);
          pins != model.pinsByStateKey.end()) {
        for (BoolExpr* expr : {pins->second.clock, pins->second.clear, pins->second.preset}) {
          enqueueStateDependenciesFromExpr(expr);
        }
      }
      if (const auto memory = memoryOfCell.find(key);
          memory != memoryOfCell.end()) {
        for (const auto termID : memory->second->writeClockTermIDs) {
          if (const auto clock = outputExprByTerm.find(termID);
              clock != outputExprByTerm.end()) {
            enqueueStateDependenciesFromExpr(clock->second);
          }
        }
      }
    }

    if (pendingWorkQueue.empty()) {
      continue;
    }

    std::vector<size_t> batchPendingIndexes;
    std::vector<naja::DNL::DNLID> batchOutputTerms;
    std::unordered_set<naja::DNL::DNLID> batchOutputTermSet;
    while (!pendingWorkQueue.empty()) {
      const size_t pendingIndex = pendingWorkQueue.front();
      pendingWorkQueue.pop_front();
      const auto& pending = ctx.pendingTransitions[pendingIndex];
      batchPendingIndexes.push_back(pendingIndex);
      artifacts.requiredStateKeys.insert(pending.stateKey);
      artifacts.requiredStateKeys.insert(pending.complementedStateKeys.begin(),
                                         pending.complementedStateKeys.end());

      for (const auto& [_, term] : getPendingUpdateTerms(pending)) {
        if (materializedOutputTerms.insert(term.termID).second &&
            batchOutputTermSet.insert(term.termID).second) {
          batchOutputTerms.push_back(term.termID);
        }
      }
      for (const auto& clockTerm : pending.clockTermIDs) {
        const bool alreadyMaterialized =
            !materializedOutputTerms.insert(clockTerm.termID).second;
        if ((!alreadyMaterialized ||
             hasBuildableCombinationalRoot(ctx.dnl, clockTerm.termID, ctx.boundary)) &&
            batchOutputTermSet.insert(clockTerm.termID).second) {
          batchOutputTerms.push_back(clockTerm.termID);
        }
      }
    }

    if (!batchOutputTerms.empty()) {
      const auto dependencyOutputs = materializeBuilderOutputs(
          batchOutputTerms, builderInputs, termDNLID2varID,
          ctx.collectedSkippedOutputs, ctx.secDiagEnabled, ctx.topName.c_str(),
          "dependency build", ctx.boundary, /*modelXConstants=*/true,
          ctx.builder.modelsHighImpedance(), ctx.builder.readsPads());
      appendUniqueTermIDs(builderInputs, dependencyOutputs.inputs);
      appendUniqueTermIDs(builderOutputs, dependencyOutputs.outputs);
      mergeBuilderTermVarIDs(termDNLID2varID,
                             dependencyOutputs.termDNLID2varID);
      recordBoundaryInputVars(ctx, builderInputs, termDNLID2varID, model);
      assignUnknownReadStateVars(dependencyOutputs.unknownReadVars, model);
      for (const auto& [termID, expr] : dependencyOutputs.outputExprByTerm) {
        outputExprByTerm.insert_or_assign(termID, expr);
      }
      for (const auto& [termID, info] :
           dependencyOutputs.skippedOutputsByTerm) {
        skippedOutputsByTerm.emplace(termID, info);
      }
      refreshClockCarrierVarIDs();
    }

    for (const auto pendingIndex : batchPendingIndexes) {
      const auto& pending = ctx.pendingTransitions[pendingIndex];
      std::optional<ConnectivitySkipInfo> skippedPinInfo;
      bool abortPending = false;
      for (const auto& [modelTerm, term] : getPendingUpdateTerms(pending)) {
        const auto skippedIt = skippedOutputsByTerm.find(term.termID);
        if (skippedIt == skippedOutputsByTerm.end()) {
          continue;
        }
        if (auto skipInfo = getConnectivitySkipInfo(skippedIt->second)) {
          skippedPinInfo = *skipInfo;
          skippedPinInfo->detail =
              "Sequential terminal `" + modelTerm->getName().getString() +
              "` was skipped because " + skippedIt->second.detail;
          break;
        }
        markOpaqueState(pending, "unsupported sequential terminal `" +
                                     modelTerm->getName().getString() +
                                     "`: " + skippedIt->second.detail);
        abortPending = true;
        break;
      }

      if (!skippedPinInfo.has_value() && !abortPending) {
        for (const auto& clockTerm : pending.clockTermIDs) {
          const auto skippedIt = skippedOutputsByTerm.find(clockTerm.termID);
          if (skippedIt == skippedOutputsByTerm.end()) {
            continue;
          }
          if (auto skipInfo = getConnectivitySkipInfo(skippedIt->second)) {
            skippedPinInfo = *skipInfo;
            skippedPinInfo->detail =
                "Sequential clock pin was skipped because " +
                skippedIt->second.detail;
            break;
          }
          markOpaqueState(pending, "unsupported sequential clock pin: " +
                                       skippedIt->second.detail);
          abortPending = true;
          break;
        }
      }

      if (abortPending) {
        continue;
      }
      if (skippedPinInfo.has_value()) {
        markConnectivitySkippedState(pending.stateKey, *skippedPinInfo);
        for (const auto& complementedKey : pending.complementedStateKeys) {
          markConnectivitySkippedState(complementedKey, *skippedPinInfo);
        }
        continue;
      }

      AsyncStateControl asyncControl;
      GatedClock gatedClock;
      RegionUpdate regionUpdate;
      StatePins pins;
      BoolExpr* holdExpr = nullptr;
      BoolExpr* nextStateExpr =
          buildNextStateExpr(pending, termDNLID2varID, pureClockCarrierTermIDs,
                             topClockCarrierVarIDs, clockEventByCarrierVarID,
                             outputExprByTerm, clockValues, stepIsClockCycle,
                             pending.isLatch ? nullptr : &holdExpr,
                             &asyncControl, &gatedClock, &regionUpdate, &pins);
      auto clockEvent = classifyPendingClockEvent(
          pending, termDNLID2varID, outputExprByTerm, clockEventByCarrierVarID);
      model.hasLatches = model.hasLatches || pending.isLatch;
      // With the clocks as signals a latch is open wherever its enable is 1,
      // whatever makes that signal (IEEE 1800-2017, 9.2.2.3), and the caller
      // follows it (latchByVar).
      const bool isLatchOfSignals = pending.isLatch && !stepIsClockCycle;
      if (isLatchOfSignals) {
        const auto varIt = model.inputVarByKey.find(pending.stateKey);
        if (varIt == model.inputVarByKey.end() || gatedClock.pin == nullptr) {
          markOpaqueState(pending, "latch enable is not modelled");
          continue;
        }
        if (latchControlMayFire(pending, termDNLID2varID, outputExprByTerm)) {
          markOpaqueState(pending, "latch with clear or preset is not supported");
          continue;
        }
        nextStateExpr = makeIte(gatedClock.pin, gatedClock.data,
                                BoolExpr::Var(varIt->second));
        clockEvent.reset();
      }
      // Open only while the clock is low and gated, `!clk & g`, as in a
      // latch-based memory: when the positive-edge state samples the latch
      // holds `g ? data : q`, the step-transparent form of a data-enabled
      // latch, so it takes that model as positive-phase state.
      // `buildNextStateExpr` already folded the gate as a clock enable.
      const bool lowPhaseGatedLatch =
          pending.isLatch && clockEvent.has_value() &&
          clockEvent->phase == ClockPhase::Neg && clockEvent->enable != nullptr;
      if (pending.isLatch && !isLatchOfSignals &&
          (lowPhaseGatedLatch ||
           (!clockEvent.has_value() &&
            KEPLER_FORMAL::Config::getSecDataLatchModel()))) {
        // The enable is data logic, not a clock phase: the latch is state on
        // the global step with next value `enable ? data : q`, and readers
        // see that value (the synchronous latch model). It stays opaque when
        // its output reaches a clock, since clock events must resolve to a
        // top clock, or when a clear or preset can fire.
        bool feedsClock = false;
        std::vector<size_t> stateVars;
        for (const auto& key : pending.complementedStateKeys) {
          const auto varIt = model.inputVarByKey.find(key);
          feedsClock = feedsClock || varIt == model.inputVarByKey.end() ||
              topClockCarrierVarIDs.contains(varIt->second) ||
              clockEventByCarrierVarID.contains(varIt->second);
        }
        const auto stateVarIt = model.inputVarByKey.find(pending.stateKey);
        feedsClock = feedsClock || stateVarIt == model.inputVarByKey.end() ||
            topClockCarrierVarIDs.contains(stateVarIt->second) ||
            clockEventByCarrierVarID.contains(stateVarIt->second);
        BoolExpr* enable = feedsClock ? nullptr
            : lowPhaseGatedLatch
                ? clockEvent->enable
                : buildPendingClockExpr(pending, termDNLID2varID, outputExprByTerm);
        if (enable == nullptr) {
          markOpaqueState(pending,
                          !feedsClock ? "latch enable does not resolve to one "
                                        "phase of a clock"
                          : lowPhaseGatedLatch
                              ? "latch drives a clock"
                              : "data-enabled latch drives a clock");
          continue;
        }
        if (latchControlMayFire(pending, termDNLID2varID, outputExprByTerm)) {
          markOpaqueState(pending, "latch with clear or preset is not supported");
          continue;
        }
        if (lowPhaseGatedLatch) {
          clockEvent->phase = ClockPhase::Pos;
          artifacts.lowPhaseLatchKeys.insert(pending.stateKey);
          artifacts.lowPhaseLatchKeys.insert(
              pending.complementedStateKeys.begin(),
              pending.complementedStateKeys.end());
        } else {
          nextStateExpr = makeIte(enable, nextStateExpr,
                                  BoolExpr::Var(stateVarIt->second));
        }
        artifacts.dataLatchExprByKey.emplace(pending.stateKey, nextStateExpr);
        for (const auto& complementedKey : pending.complementedStateKeys) {
          artifacts.dataLatchExprByKey.emplace(complementedKey,
                                               BoolExpr::Not(nextStateExpr));
        }
        dataLatchPendingByKey.emplace(pending.stateKey, &pending);
      } else if (pending.isLatch && !isLatchOfSignals) {
        if (const auto reason = getLatchAbstractionUnsupportedReason(
                pending, clockEvent, nextStateExpr, latchStateVarIDs, model,
                termDNLID2varID, outputExprByTerm)) {
          markOpaqueState(pending, *reason);
          continue;
        }
        if (clockEvent->phase == ClockPhase::Pos) {
          // Open while the clock is high: closes at the falling edge.
          clockEvent->phase = ClockPhase::Neg;
          highPhaseLatchPendingByKey.emplace(pending.stateKey, &pending);
        } else {
          // Open while the clock is low: a wire when the state samples.
          lowPhaseLatchPendingByKey.emplace(pending.stateKey, &pending);
          artifacts.transparentLatchExprByKey.emplace(pending.stateKey,
                                                      nextStateExpr);
          for (const auto& complementedKey : pending.complementedStateKeys) {
            artifacts.transparentLatchExprByKey.emplace(
                complementedKey, BoolExpr::Not(nextStateExpr));
          }
        }
      }
      logUnpublishedTransitionSupport(ctx, model, pending, nextStateExpr,
                                      termDNLID2varID, topClockCarrierVarIDs,
                                      pureClockCarrierTermIDs);
      model.nextStateExprByStateKey.emplace(pending.stateKey, nextStateExpr);
      if (ctx.clockLevels) {
        model.pinsByStateKey.emplace(pending.stateKey, pins);
        enqueueStateDependenciesFromExpr(pins.clock);
      }
      if (const auto& next = pending.sequentialState->nextState;
          next.isValid() &&
          (next.nodes[next.root].operation ==
           naja::NL::SNLDesignModeling::BooleanExpression::Operator::Not) !=
              pending.stateOutputIsComplemented) {
        model.complementStoringStates.insert(pending.stateKey);
      }
      BoolExpr* clockExpr = nullptr;
      if (clockEvent.has_value()) {
        model.clockEventByStateKey.emplace(pending.stateKey, *clockEvent);
      } else if (!pending.isLatch) {
        clockExpr =
            buildPendingClockExpr(pending, termDNLID2varID, outputExprByTerm);
        model.unclassifiedClocks.push_back(clockExpr);
        model.clockExprByStateKey.emplace(pending.stateKey, clockExpr);
      }
      if (asyncControl.active != nullptr && !pending.isLatch) {
        model.asyncControlByStateKey.emplace(pending.stateKey, asyncControl);
      }
      if (gatedClock.pin != nullptr) {
        recordClockPin(pending.stateKey, gatedClock, pending.isLatch);
      }
      if (regionUpdate.region != naja::NL::NLDB0::UpdateRegion::Design) {
        model.regionUpdateByStateKey.emplace(pending.stateKey, regionUpdate);
      }
      if (holdExpr != nullptr) {
        artifacts.holdExprByKey.emplace(pending.stateKey, holdExpr);
      }
      for (const auto& complementedKey : pending.complementedStateKeys) {
        model.nextStateExprByStateKey.emplace(complementedKey,
                                              BoolExpr::Not(nextStateExpr));
        if (ctx.clockLevels) {
          pins.complemented = !pending.stateOutputIsComplemented;
          model.pinsByStateKey.emplace(complementedKey, pins);
        }
        if (clockEvent.has_value()) {
          model.clockEventByStateKey.emplace(complementedKey, *clockEvent);
        } else if (clockExpr != nullptr) {
          model.clockExprByStateKey.emplace(complementedKey, clockExpr);
        }
        if (asyncControl.active != nullptr && !pending.isLatch) {
          model.asyncControlByStateKey.emplace(
              complementedKey, AsyncStateControl{asyncControl.active,
                                                 BoolExpr::Not(asyncControl.value)});
        }
        if (gatedClock.pin != nullptr) {
          recordClockPin(
              complementedKey,
              GatedClock{gatedClock.pin, BoolExpr::Not(gatedClock.data)},
              pending.isLatch);
        }
        if (holdExpr != nullptr) {
          artifacts.holdExprByKey.emplace(complementedKey,
                                          BoolExpr::Not(holdExpr));
        }
        stateDependencyWorkQueue.push_back(complementedKey);
      }
      stateDependencyWorkQueue.push_back(pending.stateKey);
    }
  }
  gateStructuredMemoryWritesByClock(
      ctx, outputExprByTerm, pureClockCarrierTermIDs,
      clockEventByCarrierVarID, clockValues, model,
      model.memoryClockEventByKey);
  if (!stepIsClockCycle && !ctx.clockLevels) {
    clockMemoryCellsBySignal(ctx, outputExprByTerm, pureClockCarrierTermIDs,
                             clockEventByCarrierVarID, clockValues, model);
  }
  clockMemoryReadRegisters(
      ctx, outputExprByTerm, pureClockCarrierTermIDs,
      clockEventByCarrierVarID, clockValues, model,
      artifacts.holdExprByKey);
  std::vector<bool> memoryWrittenOnFallingEdge;
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    memoryWrittenOnFallingEdge.push_back(false);
    auto& clocks = artifacts.memoryWriteClocks.emplace_back();
    if (pendingMemory.writeClockMissing) {
      clocks.emplace_back();
    }
    std::vector<ClockEvent> edges;
    for (const auto termID : pendingMemory.writeClockTermIDs) {
      std::optional<SignalKey>& domain = clocks.emplace_back();
      const auto exprIt = outputExprByTerm.find(termID);
      if (exprIt == outputExprByTerm.end() || exprIt->second == nullptr) {
        continue;  // LCOV_EXCL_LINE
      }
      if (const auto event = classifyClockEventExpression(
              exprIt->second, clockEventByCarrierVarID)) {
        domain = event->domain;
        if (event->phase == ClockPhase::Neg) {
          memoryWrittenOnFallingEdge.back() = true;
        }
        edges.push_back(*event);
        if (pureClockCarrierTermIDs.contains(termID)) {
          edges.back().enable = nullptr;
        }
      } else if (exprIt->second->getOp() == Op::VAR) {
        // A clock input that clocks no register.
        for (const auto& key : model.environmentInputs) {
          const auto var = model.inputVarByKey.find(key);
          if (var != model.inputVarByKey.end() &&
              var->second == exprIt->second->getId()) {
            domain = key;
            break;
          }
        }
      }
    }
    // Ports with clock pins of their own, all on one clock.
    const bool severalPins =
        edges.size() > 1 && edges.size() == clocks.size() &&
        std::all_of(edges.begin(), edges.end(), [&](const auto& edge) {
          return edge.domain == edges.front().domain;
        });
    const bool oneEdge =
        severalPins &&
        std::all_of(edges.begin(), edges.end(), [&](const auto& edge) {
          return edge.phase == edges.front().phase && clockEventIsUngated(edge);
        });
    artifacts.memoryOnSeveralEdges.push_back(severalPins && !oneEdge);
    for (const auto& cell : pendingMemory.cellStates) {
      if (oneEdge && !pendingMemory.registeredRead) {
        model.memoryClockEventByKey.emplace(cell.key, edges.front());
      }
    }
  }
  // The latches open while the clock is low, by variable.
  std::unordered_map<size_t, SignalKey> lowPhaseLatchByVar;
  const auto addLowPhaseLatch = [&](const PendingTransition& pending) {
    const auto add = [&](const SignalKey& key) {
      if (const auto varIt = model.inputVarByKey.find(key);
          varIt != model.inputVarByKey.end()) {
        lowPhaseLatchByVar.emplace(varIt->second, pending.stateKey);
      }
    };
    add(pending.stateKey);
    std::for_each(pending.complementedStateKeys.begin(),
                  pending.complementedStateKeys.end(), add);
  };
  for (const auto& [_, pending] : lowPhaseLatchPendingByKey) {
    addLowPhaseLatch(*pending);
  }
  for (const auto& [key, pending] : dataLatchPendingByKey) {
    if (artifacts.lowPhaseLatchKeys.contains(key)) {
      addLowPhaseLatch(*pending);
    }
  }
  if (!lowPhaseLatchByVar.empty()) {
    // Reader-edge rule for these latches. A latch follows the level of its own
    // clock and holds through the other level (Paykin, Huffman, Zimmerman,
    // Beerel, "Formal Verification of Flow Equivalence in Desynchronized
    // Designs", arXiv 2004.10655, 2020, sec. III.B), so what a reader sees
    // depends on the edge it samples at (NASA CR-4521, sec. 4.1.1). A reader
    // on the rising edge samples as the latch closes and sees its data: the
    // latch is a wire for it. A reader on the falling edge samples as the
    // latch opens and sees the value held through the high phase, so the latch
    // is then kept as state. An edge of another clock comes in either phase
    // (Clarke, Kroening and Yorav, ICCD 2003, sec. 2.2): the latch puts what
    // it drives in the domain of its clock.
    std::unordered_map<size_t, BoolExpr*> valueByVar;
    const auto addValue = [&](const SignalKey& key, BoolExpr* value) {
      if (const auto varIt = model.inputVarByKey.find(key);
          varIt != model.inputVarByKey.end()) {
        valueByVar.emplace(varIt->second, value);
      }
    };
    for (const auto* values :
         {&artifacts.transparentLatchExprByKey, &artifacts.dataLatchExprByKey,
          &model.memoryReadExprByKey}) {
      for (const auto& [key, value] : *values) {
        addValue(key, value);
      }
    }
    std::unordered_set<size_t> memoryReadVars;
    for (const auto& [key, _] : model.memoryReadExprByKey) {
      if (const auto varIt = model.inputVarByKey.find(key);
          varIt != model.inputVarByKey.end()) {
        memoryReadVars.insert(varIt->second);
      }
    }

    std::unordered_set<SignalKey, SignalKeyHash> readOnFallingEdge;
    std::unordered_set<SignalKey, SignalKeyHash> readThroughMemory;
    std::set<std::tuple<SignalKey, size_t, bool>> visited;
    const std::function<void(BoolExpr*, const SignalKey&, bool)> readAsHeld =
        [&](BoolExpr* expr, const SignalKey& domain, bool throughMemory) {
          for (const auto varID : expr->getSupportVars()) {
            if (const auto latchIt = lowPhaseLatchByVar.find(varID);
                latchIt != lowPhaseLatchByVar.end()) {
              if (model.clockEventByStateKey.at(latchIt->second).domain ==
                  domain) {
                (throughMemory ? readThroughMemory : readOnFallingEdge)
                    .insert(latchIt->second);
              }
              continue;
            }
            const auto valueIt = valueByVar.find(varID);
            if (valueIt != valueByVar.end() &&
                visited.emplace(domain, varID, throughMemory).second) {
              readAsHeld(valueIt->second, domain,
                         throughMemory || memoryReadVars.contains(varID));
            }
          }
        };
    std::set<SignalKey, SignalKeyLess> domains;
    for (const auto& [key, event] : model.clockEventByStateKey) {
      domains.insert(event.domain);
      const auto varIt = model.inputVarByKey.find(key);
      const auto nextIt = model.nextStateExprByStateKey.find(key);
      if (event.phase == ClockPhase::Neg &&
          nextIt != model.nextStateExprByStateKey.end() &&
          (varIt == model.inputVarByKey.end() ||
           !lowPhaseLatchByVar.contains(varIt->second))) {
        readAsHeld(nextIt->second, event.domain, false);
      }
    }
    for (const auto& [_, event] : model.memoryClockEventByKey) {
      domains.insert(event.domain);
    }

    std::set<SignalKey, SignalKeyLess> latchDomains;
    for (const auto& [_, key] : lowPhaseLatchByVar) {
      latchDomains.insert(model.clockEventByStateKey.at(key).domain);
    }
    model.latchClockDomains.assign(latchDomains.begin(), latchDomains.end());
    std::unordered_map<size_t, std::set<SignalKey, SignalKeyLess>> domainsByVar;
    const std::function<std::set<SignalKey, SignalKeyLess>(BoolExpr*)>
        latchDomainsOf = [&](BoolExpr* expr) {
          std::set<SignalKey, SignalKeyLess> read;
          for (const auto varID : expr->getSupportVars()) {
            const auto latchIt = lowPhaseLatchByVar.find(varID);
            const auto valueIt = valueByVar.find(varID);
            if (latchIt == lowPhaseLatchByVar.end() &&
                valueIt == valueByVar.end()) {
              continue;
            }
            // Entered before its value is read: a loop has no value.
            if (domainsByVar.try_emplace(varID).second) {
              auto through = latchDomainsOf(valueIt->second);
              if (latchIt != lowPhaseLatchByVar.end()) {
                through.insert(
                    model.clockEventByStateKey.at(latchIt->second).domain);
              }
              domainsByVar[varID] = std::move(through);
            }
            const auto& through = domainsByVar.at(varID);
            read.insert(through.begin(), through.end());
          }
          return read;
        };
    if (domains.size() > 1) {
      for (const auto* readers :
           {&model.nextStateExprByStateKey, &model.observedOutputExprByKey}) {
        for (const auto& [key, expr] : *readers) {
          if (auto read = latchDomainsOf(expr); !read.empty()) {
            artifacts.latchDomainsByReader.emplace(key, std::move(read));
          }
        }
      }
    }
    // State on a clock that is no recognized clock event, or in a memory
    // written on a clock input that clocks no register, is in no domain. The
    // words of a memory take their writes on the step, whichever edge its
    // clock uses, which is not the edge of a write on the falling one.
    const auto readOffClock = [&](const SignalKey& key,
                                  const std::optional<SignalKey>& clock) {
      const auto nextIt = model.nextStateExprByStateKey.find(key);
      if (nextIt == model.nextStateExprByStateKey.end()) {
        return;  // LCOV_EXCL_LINE
      }
      auto read = latchDomainsOf(nextIt->second);
      if (clock.has_value()) {
        read.erase(*clock);
      }
      if (!read.empty()) {
        artifacts.latchDomainsReadOffClock.emplace(key, std::move(read));
      }
    };
    for (const auto& [key, _] : model.clockExprByStateKey) {
      readOffClock(key, std::nullopt);
    }
    for (size_t i = 0; i < ctx.pendingMemoryInstances.size(); ++i) {
      const auto& memory = ctx.pendingMemoryInstances[i];
      const auto& clocks = artifacts.memoryWriteClocks[i];
      const std::optional<SignalKey> clock =
          clocks.size() == 1 && !memoryWrittenOnFallingEdge[i]
              ? clocks.front()
              : std::nullopt;
      if (clock.has_value() && latchDomains.size() == 1 &&
          latchDomains.contains(*clock)) {
        continue;
      }
      for (const auto& cell : memory.cellStates) {
        readOffClock(cell.key, clock);
      }
    }

    const auto keysOf = [](const PendingTransition& pending) {
      std::vector<SignalKey> keys = pending.complementedStateKeys;
      keys.push_back(pending.stateKey);
      return keys;
    };
    for (const auto& key : readOnFallingEdge) {
      const auto pendingIt = lowPhaseLatchPendingByKey.find(key);
      if (pendingIt == lowPhaseLatchPendingByKey.end()) {
        continue;  // a gated one is state already
      }
      for (const auto& pin : keysOf(*pendingIt->second)) {
        auto value = artifacts.transparentLatchExprByKey.extract(pin);
        artifacts.dataLatchExprByKey.emplace(pin, value.mapped());
        artifacts.lowPhaseLatchKeys.insert(pin);
        model.clockEventByStateKey.at(pin).phase = ClockPhase::Pos;
      }
      dataLatchPendingByKey.emplace(key, pendingIt->second);
    }
    for (const auto& key : readThroughMemory) {
      // The read data stands in one formula for the readers on both edges.
      const auto wireIt = lowPhaseLatchPendingByKey.find(key);
      const auto stateIt = dataLatchPendingByKey.find(key);
      const auto& pending = stateIt == dataLatchPendingByKey.end()
                                ? *wireIt->second
                                : *stateIt->second;
      markOpaqueState(pending,
                      "latch open while the clock is low addresses a memory "
                      "read on the falling clock edge");
      for (const auto& pin : keysOf(pending)) {
        artifacts.transparentLatchExprByKey.erase(pin);
        artifacts.dataLatchExprByKey.erase(pin);
        model.nextStateExprByStateKey.erase(pin);
        model.clockEventByStateKey.erase(pin);
      }
      dataLatchPendingByKey.erase(key);
    }
  }
  if (!dataLatchPendingByKey.empty()) {
    // A data-enabled latch reading another one sees that one's value for the
    // step, so the values are resolved in dependency order. Latches that can
    // be open together in a loop have no order and stay opaque.
    auto& latches = artifacts.dataLatchExprByKey;
    // The same values as state on the falling edge reads them, a latch open
    // only while the clock is low left as it was held.
    auto& onFallingEdge = artifacts.fallingEdgeLatchExprByKey;
    onFallingEdge = latches;
    std::unordered_map<size_t, SignalKey> ownerByVar;
    for (const auto& [key, pending] : dataLatchPendingByKey) {
      ownerByVar.emplace(model.inputVarByKey.at(key), key);
      for (const auto& complementedKey : pending->complementedStateKeys) {
        if (const auto varIt = model.inputVarByKey.find(complementedKey);
            varIt != model.inputVarByKey.end()) {
          ownerByVar.emplace(varIt->second, key);
        }
      }
    }
    std::unordered_map<SignalKey, std::vector<SignalKey>, SignalKeyHash> readersOf;
    std::unordered_map<SignalKey, size_t, SignalKeyHash> unresolvedReads;
    std::vector<SignalKey> ready;
    for (const auto& [key, _] : dataLatchPendingByKey) {
      size_t reads = 0;
      for (const auto varID : latches.at(key)->getSupportVars()) {
        const auto ownerIt = ownerByVar.find(varID);
        if (ownerIt != ownerByVar.end() && ownerIt->second != key) {
          readersOf[ownerIt->second].push_back(key);
          ++reads;
        }
      }
      unresolvedReads.emplace(key, reads);
      if (reads == 0) {
        ready.push_back(key);
      }
    }
    while (!ready.empty()) {
      const SignalKey key = ready.back();
      ready.pop_back();
      const auto valueOf = [&](BoolExpr* value) {
        std::unordered_map<size_t, BoolExpr*> replacement{
            {model.inputVarByKey.at(key), value}};
        for (const auto& complementedKey :
             dataLatchPendingByKey.at(key)->complementedStateKeys) {
          if (const auto varIt = model.inputVarByKey.find(complementedKey);
              varIt != model.inputVarByKey.end()) {
            replacement.emplace(varIt->second, BoolExpr::Not(value));
          }
        }
        return replacement;
      };
      const auto replacement = valueOf(latches.at(key));
      for (const auto& reader : readersOf[key]) {
        latches[reader] =
            substituteBoolExprVariableExpressions(latches.at(reader), replacement);
        if (!artifacts.lowPhaseLatchKeys.contains(key)) {
          onFallingEdge[reader] = substituteBoolExprVariableExpressions(
              onFallingEdge.at(reader), valueOf(onFallingEdge.at(key)));
        }
        if (--unresolvedReads.at(reader) == 0) {
          ready.push_back(reader);
        }
      }
    }
    for (const auto& [key, pending] : dataLatchPendingByKey) {
      if (unresolvedReads.at(key) == 0) {
        model.nextStateExprByStateKey[key] = latches.at(key);
        for (const auto& complementedKey : pending->complementedStateKeys) {
          latches[complementedKey] = BoolExpr::Not(latches.at(key));
          onFallingEdge[complementedKey] =
              BoolExpr::Not(onFallingEdge.at(key));
          model.nextStateExprByStateKey[complementedKey] = latches.at(complementedKey);
        }
        continue;
      }
      markOpaqueState(*pending,
                      "data-enabled latch in a loop of latches open together");
      latches.erase(key);
      model.nextStateExprByStateKey.erase(key);
      for (const auto& complementedKey : pending->complementedStateKeys) {
        latches.erase(complementedKey);
        model.nextStateExprByStateKey.erase(complementedKey);
      }
    }
  }
  if (ctx.secDiagEnabled) {
    fprintf(stderr,
            "SEC diag: extract(%s) rebuilt next-state exprs=%zu init=%zu "
            "data_latches=%zu\n",
            ctx.topName.c_str(), model.nextStateExprByStateKey.size(),
            model.initialStateValueByKey.size(),
            artifacts.dataLatchExprByKey.size());
    fflush(stderr);
  }

  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    if (pendingMemory.registeredRead) {
      for (const auto& cell : pendingMemory.cellStates) {
        artifacts.registeredReadMemoryCellKeys.insert(cell.key);
      }
    }
  }

  if (!highPhaseLatchPendingByKey.empty()) {
    // Reader-edge rule. What a reader sees of a latch depends on the clock
    // phase it samples in (Fura, Windley, Cohen, NASA CR-4521, 1993, sec.
    // 4.1.1): while the enable is high a transparent latch passes its data
    // input, and the high-to-low transition holds it (Payne, NPS thesis,
    // 1998, pp. 60-61). A latch open while the clock is high therefore shows
    // a reader on the rising edge its held value, the negative-phase state
    // above, and shows a reader on the falling edge, which samples as the
    // latch closes, its data input: for that reader the latch is a wire. A
    // flop takes the place of the destination latch of that report, being a
    // latch pair itself (NASA CR-189698, 1992, sec. 3.1.1).
    // The same report finds no single abstraction for a latch read in both
    // phases, so that case is left unsupported.
    std::unordered_map<size_t, SignalKey> latchKeyByVar;
    const auto addLatchVar = [&](const SignalKey& stateKey,
                                 const SignalKey& latchKey) {
      if (const auto varIt = model.inputVarByKey.find(stateKey);
          varIt != model.inputVarByKey.end()) {
        latchKeyByVar.emplace(varIt->second, latchKey);
      }
    };
    for (const auto& [key, pending] : highPhaseLatchPendingByKey) {
      addLatchVar(key, key);
      for (const auto& complementedKey : pending->complementedStateKeys) {
        addLatchVar(complementedKey, key);
      }
    }
    std::unordered_set<SignalKey, SignalKeyHash> readOnClosingEdge;
    std::unordered_set<SignalKey, SignalKeyHash> readOtherwise;
    // The data of an asynchronous memory read is a function of the address
    // and the words (IEEE 1800-2017, 7.4.6): what reads the data reads, in
    // the same moment, what the address reads.
    std::unordered_map<size_t, BoolExpr*> memoryReadByVar;
    for (const auto& [key, expr] : model.memoryReadExprByKey) {
      if (const auto varIt = model.inputVarByKey.find(key);
          varIt != model.inputVarByKey.end()) {
        memoryReadByVar.emplace(varIt->second, expr);
      }
    }
    // The latches that gate the write clock of a memory word. Such a latch is
    // not replaced by its data: the word is left out.
    std::unordered_set<SignalKey, SignalKeyHash> gatesMemoryWrite;
    const auto recordReads = [&](BoolExpr* expr, const SignalKey* reader) {
      // A memory word changes at the edge that writes it, as a register does.
      const ClockEvent* readerEvent = nullptr;
      std::set<size_t> gateOfWord;
      if (reader != nullptr) {
        if (const auto eventIt = model.clockEventByStateKey.find(*reader);
            eventIt != model.clockEventByStateKey.end()) {
          readerEvent = &eventIt->second;
        } else if (const auto cellIt = model.memoryClockEventByKey.find(*reader);
                   cellIt != model.memoryClockEventByKey.end()) {
          readerEvent = &cellIt->second;
          if (readerEvent->enable != nullptr) {
            const auto vars = readerEvent->enable->getSupportVars();
            gateOfWord.insert(vars.begin(), vars.end());
          }
        }
      }
      std::vector<BoolExpr*> pendingReads{expr};
      std::unordered_set<size_t> followed;
      while (pendingReads.size() != 0) {
        BoolExpr* read = pendingReads.back();
        pendingReads.pop_back();
        for (const auto varID : read->getSupportVars()) {
          if (const auto dataIt = memoryReadByVar.find(varID);
              dataIt != memoryReadByVar.end()) {
            if (followed.insert(varID).second) {
              pendingReads.push_back(dataIt->second);
            }
            continue;
          }
          const auto latchIt = latchKeyByVar.find(varID);
          if (latchIt == latchKeyByVar.end()) {
            continue;
          }
          const SignalKey& latchKey = latchIt->second;
          const auto& latchEvent = model.clockEventByStateKey.at(latchKey);
          // Only state on the falling edge of the latch's own clock samples
          // as the latch closes. Outputs are observed with the rising-edge
          // state.
          const bool closingEdge =
              readerEvent != nullptr &&
              readerEvent->phase == ClockPhase::Neg &&
              readerEvent->domain == latchEvent.domain;
          (closingEdge ? readOnClosingEdge : readOtherwise).insert(latchKey);
          if (gateOfWord.count(varID) != 0) {
            gatesMemoryWrite.insert(latchKey);
          }
        }
      }
    };
    for (const auto& [key, expr] : model.nextStateExprByStateKey) {
      const auto varIt = model.inputVarByKey.find(key);
      if (model.memoryReadExprByKey.contains(key)) {
        continue;  // read with what reads its data
      }
      if (varIt == model.inputVarByKey.end() ||
          !latchKeyByVar.contains(varIt->second)) {
        recordReads(expr, &key);
      }
    }
    for (const auto& [_, expr] : model.observedOutputExprByKey) {
      recordReads(expr, nullptr);
    }
    for (const auto& [key, pending] : highPhaseLatchPendingByKey) {
      if (!readOnClosingEdge.contains(key)) {
        continue;
      }
      const auto& complementedKeys = pending->complementedStateKeys;
      if (readOtherwise.contains(key) || gatesMemoryWrite.contains(key)) {
        markOpaqueState(*pending,
                        gatesMemoryWrite.contains(key)
                            ? "latch open while the clock is high gates the "
                              "write clock of a memory"
                            : "latch open while the clock is high is read on "
                              "both clock edges");
        model.nextStateExprByStateKey.erase(key);
        model.clockEventByStateKey.erase(key);
        for (const auto& complementedKey : complementedKeys) {
          model.nextStateExprByStateKey.erase(complementedKey);
          model.clockEventByStateKey.erase(complementedKey);
        }
        continue;
      }
      BoolExpr* data = model.nextStateExprByStateKey.at(key);
      artifacts.transparentLatchExprByKey.emplace(key, data);
      for (const auto& complementedKey : complementedKeys) {
        artifacts.transparentLatchExprByKey.emplace(complementedKey,
                                                    BoolExpr::Not(data));
      }
    }
  }

  model.clockCarrierVarIDs.assign(topClockCarrierVarIDs.begin(),
                                  topClockCarrierVarIDs.end());
  std::sort(model.clockCarrierVarIDs.begin(), model.clockCarrierVarIDs.end());
  model.clockCarrierClasses = buildClockCarrierClasses(
      model.clockCarrierVarIDs, clockEventByCarrierVarID);

  return artifacts;
}

struct ClockDomainIndex {
  std::unordered_map<size_t, SignalKey> domainByStateVarID;
  std::vector<uint8_t> isClockedStateVar;
};

// A memory cell is in the domain of its write clock.
ClockDomainIndex buildClockDomainIndex(const SequentialDesignModel& model,
                                       const RebuiltTransitionArtifacts& artifacts) {
  // LCOV_EXCL_START
  ClockDomainIndex index;
  // LCOV_EXCL_STOP
  size_t maxStateVarID = 0;
  for (const auto& key : model.stateBits) {
    const auto varIt = model.inputVarByKey.find(key);
    const auto eventIt = model.clockEventByStateKey.find(key);
    const auto cellIt = model.memoryClockEventByKey.find(key);
    const ClockEvent* event = eventIt != model.clockEventByStateKey.end()
        ? &eventIt->second
        : cellIt != model.memoryClockEventByKey.end() ? &cellIt->second
                                                          : nullptr;
    if (varIt == model.inputVarByKey.end() || event == nullptr) {
      continue;
    }
    index.domainByStateVarID.emplace(varIt->second, event->domain);
    maxStateVarID = std::max(maxStateVarID, varIt->second);
  }

  index.isClockedStateVar.assign(maxStateVarID + 1, 0);
  for (const auto& [varID, _] : index.domainByStateVarID) {
    index.isClockedStateVar[varID] = 1;
  }
  return index;
}

std::string formatClockDomainName(
    const SequentialDesignModel& model,
    const SignalKey& domain) {
  const auto displayIt = model.displayNameByKey.find(domain);
  return displayIt == model.displayNameByKey.end()
             // LCOV_EXCL_START
             ? signalKeyToString(domain)  // LCOV_EXCL_LINE
             // LCOV_EXCL_STOP
             : displayIt->second;
}

std::string formatClockDomains(
    const SequentialDesignModel& model,
    const std::set<SignalKey, SignalKeyLess>& domains) {
  std::ostringstream oss;
  bool first = true;
  for (const auto& domain : domains) {
    if (!first) {
      oss << ", ";
    }
    first = false;
    oss << formatClockDomainName(model, domain);
  }
  return oss.str();
}

// LCOV_EXCL_START


// LCOV_EXCL_STOP
std::set<SignalKey, SignalKeyLess> collectClockDomainsFromExpr(
    BoolExpr* expr,
    const ClockDomainIndex& index,
    CandidateDependencyScratch& scratch) {
  std::set<SignalKey, SignalKeyLess> domains;
  if (index.isClockedStateVar.empty()) {
    return domains;  // LCOV_EXCL_LINE
  }
  for (const auto stateVarID :
       collectCandidateStateDependenciesFromExpr(
           expr, index.isClockedStateVar, scratch)) {
    const auto domainIt = index.domainByStateVarID.find(stateVarID);
    if (domainIt != index.domainByStateVarID.end()) {
      domains.insert(domainIt->second);
    }
  }
  return domains;
}

bool containsClockDomainOtherThan(
    const std::set<SignalKey, SignalKeyLess>& domains,
    const SignalKey& expectedDomain) {
  for (const auto& domain : domains) {
    if (domain != expectedDomain) {
      return true;  // LCOV_EXCL_LINE
    }
  }
  return false;
}

ConnectivitySkipInfo makeMultiClockDomainSkip(const std::string& detail) {
  return ConnectivitySkipInfo{ConnectivitySkipOrigin::MultiClockDomain, detail};
}

void composeSameDomainPhaseTransitions(SequentialDesignModel& model) {
  std::map<SignalKey, std::vector<SignalKey>, SignalKeyLess> posedgeStatesByDomain;
  std::map<SignalKey, std::vector<SignalKey>, SignalKeyLess> negedgeStatesByDomain;
  for (const auto& key : model.stateBits) {
    // A memory word changes at the edge that writes it, as a register does.
    auto eventIt = model.clockEventByStateKey.find(key);
    if (eventIt == model.clockEventByStateKey.end()) {
      eventIt = model.memoryClockEventByKey.find(key);
      if (eventIt == model.memoryClockEventByKey.end()) {
        continue;
      }
    }
    if (eventIt->second.phase == ClockPhase::Pos) {
      posedgeStatesByDomain[eventIt->second.domain].push_back(key);
    } else {
      negedgeStatesByDomain[eventIt->second.domain].push_back(key);
    }
  }

// LCOV_EXCL_START


// LCOV_EXCL_STOP
  for (const auto& [domain, posedgeStates] : posedgeStatesByDomain) {
    const auto negedgeIt = negedgeStatesByDomain.find(domain);
    if (negedgeIt == negedgeStatesByDomain.end()) {
      continue;
    }

    std::unordered_map<size_t, BoolExpr*> posedgeNextByVarID;
    posedgeNextByVarID.reserve(posedgeStates.size());
    for (const auto& key : posedgeStates) {
      const auto varIt = model.inputVarByKey.find(key);
      const auto nextIt = model.nextStateExprByStateKey.find(key);
      if (varIt != model.inputVarByKey.end() &&
          nextIt != model.nextStateExprByStateKey.end()) {
        posedgeNextByVarID.emplace(varIt->second, nextIt->second);
      }
    }

    // LCOV_EXCL_START
    // SEC macro-cycles are sampled just before the positive edge.  For a
    // LCOV_EXCL_STOP
    // positive/negative phase pair in one domain, negedge flops therefore see
    // the just-computed posedge state, while posedge flops still see old
    // negedge state from the previous macro-cycle.
    for (const auto& key : negedgeIt->second) {
      const auto nextIt = model.nextStateExprByStateKey.find(key);
      if (nextIt == model.nextStateExprByStateKey.end()) {
        continue;  // LCOV_EXCL_LINE
      }
      model.nextStateAtFallingEdgeByKey.emplace(key, nextIt->second);
      nextIt->second = substituteBoolExprVariableExpressions(
          nextIt->second, posedgeNextByVarID);
    }
  }
// LCOV_EXCL_START
}

void markMultiClockDomainConesAsSkipped(
    const RebuiltTransitionArtifacts& artifacts,
    SequentialDesignModel& model) {
  const ClockDomainIndex index = buildClockDomainIndex(model, artifacts);
  // LCOV_EXCL_STOP
  const auto& latchDomains = artifacts.latchDomainsByReader;
  const auto& offClock = artifacts.latchDomainsReadOffClock;
  if (index.domainByStateVarID.empty() && latchDomains.empty() &&
      offClock.empty()) {
    return;
  }
  // With one clock domain no cone reads two: a step is then a tick of that
  // clock (Clarke, Kroening and Yorav, ICCD 2003, section 2.2). The cones of
  // a large memory are costly to walk cell by cell.
  if (latchDomains.empty() && offClock.empty() &&
      std::all_of(
          index.domainByStateVarID.begin(), index.domainByStateVarID.end(),
          [&](const auto& entry) {
            return entry.second == index.domainByStateVarID.begin()->second;
          })) {
    return;
  }

  CandidateDependencyScratch scratch;
  // A latch the model reads through left no state in the formula.
  const auto domainsRead = [&](const SignalKey& key, BoolExpr* expr) {
    auto domains = collectClockDomainsFromExpr(expr, index, scratch);
    if (const auto readIt = latchDomains.find(key);
        readIt != latchDomains.end()) {
      domains.insert(readIt->second.begin(), readIt->second.end());
    }
    return domains;
  };
  for (const auto& key : model.stateBits) {
    // LCOV_EXCL_START
    if (model.connectivitySkipInfoByKey.find(key) !=
    // LCOV_EXCL_STOP
        model.connectivitySkipInfoByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    if (const auto readIt = offClock.find(key); readIt != offClock.end()) {
      model.connectivitySkipInfoByKey.emplace(
          key, makeMultiClockDomainSkip(
                   "State on another clock or edge reads a latch open while "
                   "its clock is low: " +
                   formatClockDomains(model, readIt->second)));
      continue;
    }
    const auto varIt = model.inputVarByKey.find(key);
    const auto domainIt = varIt == model.inputVarByKey.end()
        ? index.domainByStateVarID.end()
        : index.domainByStateVarID.find(varIt->second);
    const auto nextIt = model.nextStateExprByStateKey.find(key);
    if (domainIt == index.domainByStateVarID.end() ||
        nextIt == model.nextStateExprByStateKey.end()) {
      continue;
    }
    const auto domains = domainsRead(key, nextIt->second);
    if (!containsClockDomainOtherThan(domains, domainIt->second)) {
      continue;
    }
    model.connectivitySkipInfoByKey.emplace(  // LCOV_EXCL_LINE
        key,  // LCOV_EXCL_LINE
        makeMultiClockDomainSkip(  // LCOV_EXCL_LINE
            "State next-state cone crosses clock domains: " +  // LCOV_EXCL_LINE
            formatClockDomains(model, domains)));  // LCOV_EXCL_LINE
  }

  for (const auto& key : model.allObservedOutputs) {
    if (model.connectivitySkipInfoByKey.find(key) !=
        model.connectivitySkipInfoByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    const auto exprIt = model.observedOutputExprByKey.find(key);
    if (exprIt == model.observedOutputExprByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    const auto domains = domainsRead(key, exprIt->second);
    if (domains.size() <= 1) {
      continue;
    }
    model.connectivitySkipInfoByKey.emplace(
        key,
        makeMultiClockDomainSkip(
            "Observed output cone spans clock domains: " +
            formatClockDomains(model, domains)));
  }
}

// A memory cell is written at the edges of its write clocks: the model names
// them for the memories it keeps, so that a caller can tell a memory on
// another clock than the registers. A step that is one cycle of a clock has
// one edge of it: a memory with write ports on both edges, or behind different
// gates, is left out there, with the logic that reads it.
void publishMemoryClocks(const ExtractContext& ctx,
                         const RebuiltTransitionArtifacts& artifacts,
                         bool stepIsClockCycle,
                         SequentialDesignModel& model) {
  std::set<SignalKey, SignalKeyLess> domains;
  for (size_t i = 0; i < artifacts.memoryWriteClocks.size(); ++i) {
    const auto& cells = ctx.pendingMemoryInstances[i].cellStates;
    if (std::none_of(cells.begin(), cells.end(), [&](const auto& cell) {
          return model.nextStateExprByStateKey.contains(cell.key);
        })) {
      continue;
    }
    for (const auto& clock : artifacts.memoryWriteClocks[i]) {
      if (clock.has_value()) {
        domains.insert(*clock);
      } else {
        model.memoryClockUnknown = true;
      }
    }
    if (artifacts.memoryOnSeveralEdges[i]) {
      model.hasMemoryOnSeveralEdges = true;
      for (const auto& cell : cells) {
        if (stepIsClockCycle) {
          model.connectivitySkipInfoByKey.emplace(
              cell.key, makeMultiClockDomainSkip(
                            "a memory with write ports on both edges of one "
                            "clock or behind different clock gates"));
        }
      }
    }
  }
  model.memoryClockDomains.assign(domains.begin(), domains.end());
  for (const auto& domain : domains) {
    const auto name = model.displayNameByKey.find(domain);
    auto& inputs = model.edgeClockInputs;
    if (name != model.displayNameByKey.end() &&
        std::find(inputs.begin(), inputs.end(), name->second) == inputs.end()) {
      inputs.push_back(name->second);
    }
  }
}

// With clock edges apart the caller gives every register the edge of its
// clock, and a memory cell the edges of the clocks that write it. A cell
// without a clock would be written in every step, so such cells and the logic
// that reads them are left out.
void markMemoryCellsAsSkipped(const ExtractContext& ctx,
                              SequentialDesignModel& model) {
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    for (const auto& cell : pendingMemory.cellStates) {
      if (model.nextStateExprByStateKey.contains(cell.key) &&
          !model.clockEventByStateKey.contains(cell.key) &&
          !model.clockExprByStateKey.contains(cell.key) &&
          !model.writesByMemoryCell.contains(cell.key)) {
        model.connectivitySkipInfoByKey.emplace(
            cell.key,
            makeMultiClockDomainSkip(
                "a memory whose clocks are not known in a design checked with "
                "several clocks"));
      }
    }
  }
}

// The edge that loads a register without a clock event, when its clock pin
// follows one top input, inverted or not. The design also reads that input as
// data, so it is no recognized clock input, but the edge is known, and the
// register reads the input as its own edge leaves it (ClockValueReader).
std::optional<ClockEvent> clockPinEdge(const SequentialDesignModel& model,
                                       BoolExpr* clock) {
  ClockPhase phase = ClockPhase::Pos;
  while (clock != nullptr && clock->getOp() == Op::NOT) {
    clock = clock->getLeft();
    phase = invertClockPhase(phase);
  }
  if (clock == nullptr || clock->getOp() != Op::VAR) {
    return std::nullopt;
  }
  for (const auto& input : model.environmentInputs) {
    const auto varIt = model.inputVarByKey.find(input);
    if (varIt != model.inputVarByKey.end() &&
        varIt->second == clock->getId()) {
      return ClockEvent{input, phase, nullptr};
    }
  }
  return std::nullopt;
}

std::optional<ClockEvent> clockPinEdge(const SequentialDesignModel& model,
                                       const SignalKey& key) {
  const auto clockIt = model.clockExprByStateKey.find(key);
  return clockIt == model.clockExprByStateKey.end()
             ? std::nullopt
             : clockPinEdge(model, clockIt->second);
}

void applyRebuiltTransitionArtifacts(
    const RebuiltTransitionArtifacts& artifacts,
    SequentialDesignModel& model) {
  // The transition rebuild already closes the observed-output frontier while it
  // can still materialize missing next-state cones.  Pruning must reuse that
  // frontier instead of rewalking the whole BoolExpr model again; the latter is
  // redundant and quadratic on large designs such as BlackParrot.
  const auto& retainedStateKeys = artifacts.requiredStateKeys;
  std::vector<SignalKey> prunedStateKeys;
  model.stateBits.erase(
      std::remove_if(
          model.stateBits.begin(),
          model.stateBits.end(),
          [&](const SignalKey& key) {
            if (retainedStateKeys.find(key) != retainedStateKeys.end()) {
              // LCOV_EXCL_START
              return false;
            }
            prunedStateKeys.push_back(key);
            return true;
          }),
      model.stateBits.end());
  for (const auto& key : prunedStateKeys) {
  // LCOV_EXCL_STOP
    model.nextStateExprByStateKey.erase(key);
    model.initialStateValueByKey.erase(key);
    // LCOV_EXCL_START
    model.clockEventByStateKey.erase(key);
    model.inputVarByKey.erase(key);
  }
  model.complementedStateRelations.erase(
      std::remove_if(
          model.complementedStateRelations.begin(),
          model.complementedStateRelations.end(),
          // LCOV_EXCL_STOP
          [&](const ComplementedStateRelation& relation) {
            // LCOV_EXCL_START
            return retainedStateKeys.find(relation.primaryKey) ==
                       retainedStateKeys.end() ||
                   retainedStateKeys.find(relation.complementedKey) ==
                       retainedStateKeys.end();
          }),
      model.complementedStateRelations.end());
}

void filterUnsupportedAndUnmappedBoundary(ExtractContext& ctx, SequentialDesignModel& model) {
  // Inputs or state bits can disappear if the underlying BoolExpr builder
  // optimized them away to constants; remove them from the aligned interface.
  auto keepMappedInputs = [&](std::vector<SignalKey>& keys) {
    keys.erase(
        std::remove_if(
            keys.begin(),
            keys.end(),
            [&](const SignalKey& key) {
              return model.inputVarByKey.find(key) == model.inputVarByKey.end();
            }),
        keys.end());
  };
  keepMappedInputs(model.environmentInputs);
  keepMappedInputs(model.stateBits);
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) filtered env=%zu state=%zu\n",
        ctx.topName.c_str(),
        model.environmentInputs.size(),
        model.stateBits.size());
    fflush(stderr);
  }
}

void propagateConnectivitySkipsThroughDependencies(
    SequentialDesignModel& model) {
  std::unordered_map<size_t, SignalKey> stateKeyByVarID;
  size_t maxCandidateStateVarID = 0;
  std::deque<size_t> pendingSkippedStateVars;
  std::unordered_set<size_t> enqueuedSkippedStateVars;
  for (const auto& key : model.stateBits) {
    const auto varIt = model.inputVarByKey.find(key);
    if (varIt == model.inputVarByKey.end()) {
      continue;  // LCOV_EXCL_LINE
    }
    stateKeyByVarID.emplace(varIt->second, key);
    maxCandidateStateVarID = std::max(maxCandidateStateVarID, varIt->second);
    if (model.connectivitySkipInfoByKey.find(key) !=
            model.connectivitySkipInfoByKey.end() &&
        enqueuedSkippedStateVars.insert(varIt->second).second) {
      pendingSkippedStateVars.push_back(varIt->second);
    }
  }
  if (pendingSkippedStateVars.empty()) {
    return;
  }
  std::vector<uint8_t> isCandidateStateVar(maxCandidateStateVarID + 1, 0);
  for (const auto& [varID, _] : stateKeyByVarID) {
    isCandidateStateVar[varID] = 1;
  }

  // Reverse dependencies only need to point back into the already-owned SEC
  // interface vectors. Storing indexes here avoids copying large SignalKey path
  // objects into the temporary propagation graph, which sampling showed was
  // expensive both to allocate and to tear down on BlackParrot.
  std::vector<std::vector<size_t>> dependentStateIndexesBySourceVarID(
      isCandidateStateVar.size());
  std::vector<std::vector<size_t>> dependentOutputIndexesBySourceVarID(
      isCandidateStateVar.size());
  auto mergeDependencyIndexMap =
      [](std::vector<std::vector<size_t>>& destination,
         const std::vector<std::vector<size_t>>& source) {
        const size_t limit = std::min(destination.size(), source.size());
        for (size_t sourceVarID = 0; sourceVarID != limit; ++sourceVarID) {
          const auto& indexes = source[sourceVarID];
          if (indexes.empty()) {
            continue;
          }
          auto& mergedIndexes = destination[sourceVarID];
          mergedIndexes.insert(
              mergedIndexes.end(), indexes.begin(), indexes.end());
        }
  };
  // Precompute state-to-state and state-to-output dependency edges once. The
  // previous implementation recursively rescanned large Boolean cones every
  // time another state became skipped. We still build the reverse edges once,
  // but we now do it with one support walk per root instead of materializing a
  // giant exact dependency cache for every BoolExpr node. Sampling also showed
  // LCOV_EXCL_START
  // all TBB workers idle here, so the independent per-root scans run in
  // LCOV_EXCL_STOP
  // parallel with per-thread scratch and are merged once at the end.
  tbb::enumerable_thread_specific<ThreadLocalDependencyState> threadLocalStateDeps;
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, model.stateBits.size()),
      [&](const tbb::blocked_range<size_t>& range) {
        auto& localState = threadLocalStateDeps.local();
        if (localState.scratch.emittedEpochByVarID.size() <
            isCandidateStateVar.size()) {
          localState.scratch.emittedEpochByVarID.resize(
              isCandidateStateVar.size(), 0);
        }
        if (localState.dependenciesBySourceVarID.size() !=
            isCandidateStateVar.size()) {
          localState.dependenciesBySourceVarID.assign(
              isCandidateStateVar.size(), {});
        }
        for (size_t stateIndex = range.begin(); stateIndex != range.end(); ++stateIndex) {
          const auto& key = model.stateBits[stateIndex];
          if (model.connectivitySkipInfoByKey.find(key) !=
              model.connectivitySkipInfoByKey.end()) {
            continue;
          }
          const auto exprIt = model.nextStateExprByStateKey.find(key);  // LCOV_EXCL_LINE
          if (exprIt == model.nextStateExprByStateKey.end()) {  // LCOV_EXCL_LINE
            continue;  // LCOV_EXCL_LINE
          }
          const auto dependencies = collectCandidateStateDependenciesFromExpr(  // LCOV_EXCL_LINE
              exprIt->second, isCandidateStateVar, localState.scratch);  // LCOV_EXCL_LINE
          for (const auto dependencyVarID : dependencies) {  // LCOV_EXCL_LINE
            localState.dependenciesBySourceVarID[dependencyVarID].push_back(stateIndex);  // LCOV_EXCL_LINE
          }
        }  // LCOV_EXCL_LINE
      });
  // LCOV_EXCL_START
  for (const auto& localState : threadLocalStateDeps) {
  // LCOV_EXCL_STOP
    mergeDependencyIndexMap(
        dependentStateIndexesBySourceVarID, localState.dependenciesBySourceVarID);
  }

// LCOV_EXCL_START


// LCOV_EXCL_STOP
  tbb::enumerable_thread_specific<ThreadLocalDependencyState> threadLocalOutputDeps;
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, model.allObservedOutputs.size()),
      [&](const tbb::blocked_range<size_t>& range) {
        auto& localState = threadLocalOutputDeps.local();
        if (localState.scratch.emittedEpochByVarID.size() <
            isCandidateStateVar.size()) {
          localState.scratch.emittedEpochByVarID.resize(
              isCandidateStateVar.size(), 0);
        }
        if (localState.dependenciesBySourceVarID.size() !=
            isCandidateStateVar.size()) {
          localState.dependenciesBySourceVarID.assign(
              isCandidateStateVar.size(), {});
        }
        for (size_t outputIndex = range.begin(); outputIndex != range.end();
             // LCOV_EXCL_START
             ++outputIndex) {
             // LCOV_EXCL_STOP
          const auto& key = model.allObservedOutputs[outputIndex];
          if (model.connectivitySkipInfoByKey.find(key) !=
              model.connectivitySkipInfoByKey.end()) {
            // LCOV_EXCL_START
            continue;  // LCOV_EXCL_LINE
            // LCOV_EXCL_STOP
          }
          const auto exprIt = model.observedOutputExprByKey.find(key);
          if (exprIt == model.observedOutputExprByKey.end()) {
            continue;  // LCOV_EXCL_LINE
          }
          const auto dependencies = collectCandidateStateDependenciesFromExpr(
              exprIt->second, isCandidateStateVar, localState.scratch);
          for (const auto dependencyVarID : dependencies) {
            localState.dependenciesBySourceVarID[dependencyVarID].push_back(outputIndex);
          }
        }
      });
  for (const auto& localState : threadLocalOutputDeps) {
    mergeDependencyIndexMap(
        dependentOutputIndexesBySourceVarID, localState.dependenciesBySourceVarID);
  // LCOV_EXCL_START
  }
  // LCOV_EXCL_STOP

  auto makeDependencySkip = [&](size_t sourceVarID) -> std::optional<ConnectivitySkipInfo> {
    const auto sourceKeyIt = stateKeyByVarID.find(sourceVarID);
    if (sourceKeyIt == stateKeyByVarID.end()) {
      return std::nullopt;  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    }
    const auto skipInfoIt = model.connectivitySkipInfoByKey.find(sourceKeyIt->second);
    if (skipInfoIt == model.connectivitySkipInfoByKey.end()) {
    // LCOV_EXCL_STOP
      return std::nullopt;  // LCOV_EXCL_LINE
    // LCOV_EXCL_START
    }
    ConnectivitySkipInfo dependencySkip = skipInfoIt->second;
    dependencySkip.detail =
        "Depends on skipped state `" +
        model.displayNameByKey.at(sourceKeyIt->second) + "`: " +
        skipInfoIt->second.detail;
    return dependencySkip;
  };

  while (!pendingSkippedStateVars.empty()) {
    const size_t skippedVarID = pendingSkippedStateVars.front();
    pendingSkippedStateVars.pop_front();

    const auto dependencySkip = makeDependencySkip(skippedVarID);
    if (!dependencySkip.has_value()) {
      continue;  // LCOV_EXCL_LINE
    }

    // LCOV_EXCL_START
    if (skippedVarID < dependentStateIndexesBySourceVarID.size()) {
    // LCOV_EXCL_STOP
      for (const auto dependentStateIndex :
           dependentStateIndexesBySourceVarID[skippedVarID]) {
        // LCOV_EXCL_START
        const auto& dependentKey = model.stateBits[dependentStateIndex];  // LCOV_EXCL_LINE
        if (!model.connectivitySkipInfoByKey.emplace(dependentKey, *dependencySkip).second) {  // LCOV_EXCL_LINE
          continue;  // LCOV_EXCL_LINE
          // LCOV_EXCL_STOP
        }
        // LCOV_EXCL_START
        const auto varIt = model.inputVarByKey.find(dependentKey);  // LCOV_EXCL_LINE
        if (varIt != model.inputVarByKey.end() &&  // LCOV_EXCL_LINE
            enqueuedSkippedStateVars.insert(varIt->second).second) {  // LCOV_EXCL_LINE
          pendingSkippedStateVars.push_back(varIt->second);  // LCOV_EXCL_LINE
        }  // LCOV_EXCL_LINE
      }
      // LCOV_EXCL_STOP
    }

// LCOV_EXCL_START

    if (skippedVarID < dependentOutputIndexesBySourceVarID.size()) {
      for (const auto dependentOutputIndex :
           dependentOutputIndexesBySourceVarID[skippedVarID]) {
        const auto& dependentKey = model.allObservedOutputs[dependentOutputIndex];
        // LCOV_EXCL_STOP
        model.connectivitySkipInfoByKey.emplace(dependentKey, *dependencySkip);
      // LCOV_EXCL_START
      }
      // LCOV_EXCL_STOP
    }
  // LCOV_EXCL_START
  }
}

void partitionCoveredSignals(SequentialDesignModel& model) {
  std::vector<SignalKey> legalStateBits;
  legalStateBits.reserve(model.stateBits.size());
  for (const auto& key : model.stateBits) {
    if (model.connectivitySkipInfoByKey.find(key) != model.connectivitySkipInfoByKey.end()) {
      model.skippedStateBits.push_back(key);
      model.nextStateExprByStateKey.erase(key);
      model.initialStateValueByKey.erase(key);
      if (const auto event = model.clockEventByStateKey.find(key);
          event != model.clockEventByStateKey.end()) {
        model.skippedStateClockDomains.insert(event->second.domain);
      }
      // LCOV_EXCL_START
      model.clockEventByStateKey.erase(key);
      model.inputVarByKey.erase(key);
      continue;
    }
    legalStateBits.push_back(key);
    // LCOV_EXCL_STOP
  }
  // LCOV_EXCL_START
  model.stateBits = std::move(legalStateBits);
  // LCOV_EXCL_STOP

  for (const auto& key : model.allObservedOutputs) {
    if (model.connectivitySkipInfoByKey.find(key) != model.connectivitySkipInfoByKey.end()) {
      // LCOV_EXCL_START
      model.skippedObservedOutputs.push_back(key);
      model.observedOutputExprByKey.erase(key);
      continue;
    }
    if (model.observedOutputExprByKey.find(key) != model.observedOutputExprByKey.end()) {
    // LCOV_EXCL_STOP
      model.observedOutputs.push_back(key);
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP
  }
}

void validateExtractedModel(SequentialDesignModel& model) {
  // Missing formulas mean we do not have a sound SEC model, so report the
  // design as unsupported instead of continuing with partial information.
  for (const auto& key : model.observedOutputs) {
    if (model.observedOutputExprByKey.find(key) == model.observedOutputExprByKey.end()) {
      const auto displayIt = model.displayNameByKey.find(key);  // LCOV_EXCL_LINE
      model.unsupportedReasons.push_back(  // LCOV_EXCL_LINE
          "Missing observed output expression for `" +  // LCOV_EXCL_LINE
          (displayIt == model.displayNameByKey.end() ? signalKeyToString(key)  // LCOV_EXCL_LINE
                                                     : displayIt->second) +  // LCOV_EXCL_LINE
          "`");
    }  // LCOV_EXCL_LINE
  }
  for (const auto& key : model.stateBits) {
    if (model.nextStateExprByStateKey.find(key) == model.nextStateExprByStateKey.end()) {
      const auto displayIt = model.displayNameByKey.find(key);  // LCOV_EXCL_LINE
      model.unsupportedReasons.push_back(  // LCOV_EXCL_LINE
          "Missing next-state relation for `" +  // LCOV_EXCL_LINE
          (displayIt == model.displayNameByKey.end() ? signalKeyToString(key)  // LCOV_EXCL_LINE
                                                     : displayIt->second) +  // LCOV_EXCL_LINE
          "`");
    }  // LCOV_EXCL_LINE
  }
}

void logExtractedModelDebugSummary(const ExtractContext& ctx,
                                   const SequentialDesignModel& model) {
  if (!ctx.secDiagEnabled) {
    return;
  }

  size_t structuredMemoryCellCount = 0;
  for (const auto& pendingMemory : ctx.pendingMemoryInstances) {
    structuredMemoryCellCount += pendingMemory.cellStates.size();  // LCOV_EXCL_LINE
  }
  fprintf(
      stderr,
      "SEC diag: extract(%s) structured_memories=%zu structured_memory_cells=%zu\n",
      ctx.topName.c_str(),
      ctx.pendingMemoryInstances.size(),
      structuredMemoryCellCount);

  auto formatSignal = [&](const SignalKey& key) {
    const auto nameIt = model.displayNameByKey.find(key);
    const auto varIt = model.inputVarByKey.find(key);
    // LCOV_EXCL_START
    std::ostringstream oss;
    // LCOV_EXCL_STOP
    oss << (nameIt == model.displayNameByKey.end() ? signalKeyToString(key)
                                                   : nameIt->second);
    if (varIt != model.inputVarByKey.end()) {
      oss << "@v" << varIt->second;
    }
    // LCOV_EXCL_START
    return oss.str();
  };
  // LCOV_EXCL_STOP

  std::ostringstream stateSummary;
  for (size_t index = 0; index < model.stateBits.size(); ++index) {
    if (index != 0) {
      stateSummary << ", ";  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    stateSummary << formatSignal(model.stateBits[index]);
  }
  fprintf(
      stderr,
      "SEC diag: extract(%s) kept_states=[%s]\n",
      ctx.topName.c_str(),
      stateSummary.str().c_str());

  for (const auto& key : model.observedOutputs) {
    const auto exprIt = model.observedOutputExprByKey.find(key);
    if (exprIt == model.observedOutputExprByKey.end() || exprIt->second == nullptr) {
      continue;  // LCOV_EXCL_LINE
    }
    std::ostringstream supportSummary;
    bool first = true;
    for (const auto symbol : exprIt->second->getSupportVars()) {
      if (!first) {
        supportSummary << ", ";  // LCOV_EXCL_LINE
      }  // LCOV_EXCL_LINE
      first = false;
      supportSummary << "v" << symbol;
    }
    fprintf(
        stderr,
        "SEC diag: extract(%s) observed_support %s = [%s]\n",
        ctx.topName.c_str(),
        formatSignal(key).c_str(),
        supportSummary.str().c_str());
  }
  fflush(stderr);
}

}  // namespace

SequentialDesignModel SequentialDesignModel::extract(
    naja::NL::SNLDesign* top, const BoundaryPairs& pairs, size_t side,
    bool clockLevels, bool clockEdgesApart,
    const std::vector<std::string>& clockInputs, bool highImpedanceAsUnknown) {
  if (top == nullptr) {
    throw std::invalid_argument("SequentialDesignModel::extract: null top");
  }

  auto* universe = naja::NL::NLUniverse::get();
  if (universe == nullptr) {
    throw std::runtime_error("SequentialDesignModel::extract: NLUniverse not created");
  }

  // Split cells whose outputs read both state and inputs into storage and
  // output logic for the duration of the extraction. Declared before the
  // model so the netlist is restored after the DNL is gone.
  const StatefulCellDecomposition decomposition(top);

  SequentialDesignModel model;
  ExtractContext ctx{
      // LCOV_EXCL_START
      .top = top,
      .universe = universe,
      // LCOV_EXCL_STOP
      .previousTop = universe->getTopDesign(),
      .topName = top->getName().getString(),  // LCOV_EXCL_LINE
      .secDiagEnabled = std::getenv("KEPLER_SEC_DIAG") != nullptr,
  };
  ctx.clockInputs = clockInputs;
  ctx.clockLevels = clockLevels;
  // Whether a step of the model is a whole clock cycle.
  const bool stepIsClockCycle = !clockEdgesApart && !clockLevels;
  ctx.builder.setRetainDnl(true);
  ctx.builder.setBoundaryPairs(pairs, side);
  ctx.builder.setModelXConstants(true);
  ctx.builder.setModelHighImpedance(highImpedanceAsUnknown);
  // No article gives the value that a design reads from its own pad while the
  // outside drives against it.
  ctx.builder.setReadsPads(!clockLevels);

  // Phase 1: collect the raw boundary, classify top I/O vs sequential state,
  // and scan leaf sequentials so the later formula build knows what it must
  // reconstruct.
  collectInitialBuilderBoundary(ctx);
  collectTopInterfaceTerms(ctx, model);
  classifyBuilderBoundaryTerms(ctx, model);
  collectSequentialTransitions(ctx, model);

  if (model.hasUnsupportedFeatures()) {
    // Primitive-modeling issues are structural, not proof-related. Report them
    // immediately so large designs fail fast before the expensive cone builder
    // tries to derive BoolExprs for a transition system we already know is
    // unsupported.
    KEPLER_FORMAL::destroyDnl();
    if (ctx.previousTop != nullptr) {
      universe->setTopDesign(ctx.previousTop);  // LCOV_EXCL_LINE
    }  // LCOV_EXCL_LINE
    if (ctx.secDiagEnabled) {
      fprintf(
          stderr,
          "SEC diag: extract(%s) early unsupported exit before build\n",
          ctx.topName.c_str());
      fflush(stderr);
    // LCOV_EXCL_START
    }
    // LCOV_EXCL_STOP
    return model;
  }

  filterOpaqueBuilderInputs(ctx, model);
  skipTopOutputsReachedByOpaqueTerminals(ctx, model);

  // Phase 2: build top-output formulas, stopping at the temporary internal
  // frontiers identified during collection, then publish the SEC interface.
  buildInitialObservedOutputClouds(ctx);
  publishNormalizedBoundary(ctx, model);

  std::vector<naja::DNL::DNLID> builderInputs = ctx.builder.getInputs();
  std::vector<naja::DNL::DNLID> builderOutputs = ctx.builder.getOutputs();
  std::vector<size_t> termDNLID2varID = ctx.builder.getTermDNLID2VarID();
  recordBoundaryInputVars(ctx, builderInputs, termDNLID2varID, model);
  assignXConstantStateVars(ctx, model);
  assignUnknownReadStateVars(ctx.builder.getUnknownReadVars(), model);
  if (const auto unknownReadBase = ctx.builder.getUnknownReadVarBase()) {
    // Dependency builds below may publish more unknown-read variables, which
    // are `base + iso` in every builder, so synthetic state starts above the
    // whole range.
    model.syntheticVarFloor = std::max(
        model.syntheticVarFloor,
        *unknownReadBase + naja::DNL::get()->getDNLIsoDB().getNumIsos() + 1);
  }

  std::unordered_map<naja::DNL::DNLID, BoolExpr*> outputExprByTerm;
  const auto& outputTerms = builderOutputs;
  const auto& outputExprs = ctx.builder.getPOs();
  auto skippedOutputsByTerm = ctx.builder.getSkippedOutputs();
  // Keep only the valid formulas produced by the clause builder. Invalid
  // clouds are classified below either as skippable SEC gaps or as hard
  // unsupported logic.
  for (size_t i = 0; i < outputTerms.size(); ++i) {
    BoolExpr* expr = outputExprs[i];
    if (expr == nullptr || !expr->isValid()) {
      continue;  // LCOV_EXCL_LINE
    }
    outputExprByTerm.emplace(outputTerms[i], expr);
  }

  const auto structuredMemoryDependencyTerms =
      collectStructuredMemoryDependencyTerms(ctx);
  if (!structuredMemoryDependencyTerms.empty()) {
    // A memory pin reads an unknown value as other logic does: the cells are
    // state bits behind comparators and multiplexers, whose three-valued
    // functions carry the unknown value on (Bryant, "Formal verification of
    // memory circuits by switch-level simulation", IEEE TCAD 10(1), 1991,
    // sections 3.2 and 3.3). A read or a write with an unknown address or
    // enable bit then merges the cells it may touch, which keeps the model on
    // the safe side (Velev and Bryant, "Efficient modeling of memory arrays in
    // symbolic ternary simulation", TACAS 1998, sections 1, 4 and 5.2). A
    // write enable that is itself an unknown constant or has no driver stays
    // a disabled write, as before.
    const auto dependencyOutputs = materializeBuilderOutputs(
        structuredMemoryDependencyTerms,
        builderInputs,
        termDNLID2varID,
        ctx.collectedSkippedOutputs,
        ctx.secDiagEnabled,
        ctx.topName.c_str(),
        "structured memory dependency build", ctx.boundary,
        /*modelXConstants=*/highImpedanceAsUnknown,
        /*modelHighImpedance=*/highImpedanceAsUnknown,
        ctx.builder.readsPads());
    appendUniqueTermIDs(builderInputs, dependencyOutputs.inputs);
    appendUniqueTermIDs(builderOutputs, dependencyOutputs.outputs);
    mergeBuilderTermVarIDs(termDNLID2varID, dependencyOutputs.termDNLID2varID);
    recordBoundaryInputVars(ctx, builderInputs, termDNLID2varID, model);
    if (clockLevels) {
      assignUnknownReadStateVars(dependencyOutputs.unknownReadVars, model);
    }
    for (const auto& [termID, expr] : dependencyOutputs.outputExprByTerm) {
      outputExprByTerm.insert_or_assign(termID, expr);
    }
    for (const auto& [termID, info] : dependencyOutputs.skippedOutputsByTerm) {
      skippedOutputsByTerm.emplace(termID, info);
    }
  }
  assignStructuredMemoryStateVars(ctx, model);

  // Phase 3: materialize the observed output formulas that SEC will actually
  // compare, classifying anything missing as either a skippable connectivity
  // gap or a hard unsupported boundary.
  materializeTopObservedOutputs(
      ctx.topOutputKeyByTerm,
      outputExprByTerm,
      skippedOutputsByTerm,
      model);
  if (ctx.secDiagEnabled) {
    fprintf(
        stderr,
        "SEC diag: extract(%s) materialized output exprs observed=%zu total=%zu\n",
        ctx.topName.c_str(),
        model.observedOutputExprByKey.size(),
        outputExprByTerm.size());
    fflush(stderr);
  }

  if (clockLevels) {
    buildMemoryRegisters(ctx, model, builderInputs, builderOutputs, termDNLID2varID,
                         outputExprByTerm, skippedOutputsByTerm);
  } else if (!ctx.pendingMemoryInstances.empty()) {
    buildStructuredMemoryTransitions(
        ctx,
        model,
        builderInputs,
        builderOutputs,
        termDNLID2varID,
        outputExprByTerm,
        skippedOutputsByTerm);
  }

  // Phase 4: rebuild the next-state relations for state that can influence a
  // requested top output.
  auto rebuiltArtifacts = rebuildRequiredStateTransitions(
      ctx,
      model,
      // LCOV_EXCL_START
      builderInputs,
      builderOutputs,
      // LCOV_EXCL_STOP
      termDNLID2varID,
      outputExprByTerm,
      skippedOutputsByTerm,
      stepIsClockCycle);
  applyRebuiltTransitionArtifacts(rebuiltArtifacts, model);
  substituteDataEnabledLatches(rebuiltArtifacts, model);
  pruneUnusedXConstantStates(model);
  filterUnsupportedAndUnmappedBoundary(ctx, model);
  substituteTransparentLatches(rebuiltArtifacts, model);
  substituteMemoryReads(model, rebuiltArtifacts.holdExprByKey, clockLevels);
  publishMemoryClocks(ctx, rebuiltArtifacts, stepIsClockCycle, model);
  if (clockLevels) {
    applyClockLevels(model);
  } else if (stepIsClockCycle) {
    // Both edges of a clock are one step.
    composeSameDomainPhaseTransitions(model);
    markMultiClockDomainConesAsSkipped(rebuiltArtifacts, model);
  } else {
    markMemoryCellsAsSkipped(ctx, model);
  }

  // Phase 5: propagate connectivity skips, then retain only the outputs whose
  // cones were fully modeled.
  propagateConnectivitySkipsThroughDependencies(model);
  partitionCoveredSignals(model);
  logExtractedModelDebugSummary(ctx, model);

  // Phase 6: make sure the remaining covered interface is complete before SEC
  // hands this model to the proof engines.
  validateExtractedModel(model);

  // Restore the original top design for callers that keep using the universe.
  KEPLER_FORMAL::destroyDnl();
  if (ctx.previousTop != nullptr) {
    universe->setTopDesign(ctx.previousTop);
  }
  if (ctx.secDiagEnabled) {
    fprintf(stderr, "SEC diag: extract(%s) end\n", ctx.topName.c_str());
    fflush(stderr);
  }

  return model;
}

SignalKey SequentialDesignModel::boundarySignalKey(const BoundaryPort& port) {
  return boundaryPortKey(port);
}

size_t SequentialDesignModel::nextSyntheticVarID() const {
  return getNextSyntheticVarID(*this);
}

SignalKey SequentialDesignModel::clockLevelStateKey(const SignalKey& clock) {
  SignalKey key{{uint64_t{1} << 57}, clock.second};
  key.first.insert(key.first.end(), clock.first.begin(), clock.first.end());
  return key;
}

bool SequentialDesignModel::isUnknownOfMemory(const SignalKey& key) {
  return isXConstantStateKey(key) && !key.second.empty() && key.second.front() != 0;
}

bool SequentialDesignModel::isUnknownOutsideRows(const SignalKey& key) {
  return isXConstantStateKey(key) && !key.second.empty() && key.second.front() == kOutsideRows;
}

bool SequentialDesignModel::isUnknownConstant(const SignalKey& key) {
  return isXConstantStateKey(key);
}

SignalKey SequentialDesignModel::begunStateKey() { return {{uint64_t{1} << 57}, {}}; }

}  // namespace KEPLER_FORMAL::SEC
