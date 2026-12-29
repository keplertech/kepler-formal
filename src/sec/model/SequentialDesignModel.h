// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "BoolExpr.h"
#include "clocks/SecClockModel.h"
#include "common/SignalKey.h"
#include "../../utils/DesignBoundary.h"

namespace naja::NL {
class SNLDesign;
}

namespace KEPLER_FORMAL::SEC {

struct ComplementedStateRelation {  // LCOV_EXCL_LINE
  SignalKey primaryKey;
  SignalKey complementedKey;
};

enum class ConnectivitySkipOrigin {
  NoDriver,
  MultiDriver,
  LogicalLoop,
  MultiClockDomain,
  OpaqueInternal,
  UnknownConstant,
  ClockEdge,
};

struct ConnectivitySkipInfo {  // LCOV_EXCL_LINE
  ConnectivitySkipOrigin origin = ConnectivitySkipOrigin::NoDriver;
  std::string detail;
};

// Normalized view of a sequential design after extracting the interface we
// need for SEC: environment inputs, current-state bits, observed outputs, and
// the Boolean formulas that describe outputs and next-state updates.
struct SequentialDesignModel {  // LCOV_EXCL_LINE
  std::vector<SignalKey> environmentInputs;
  std::vector<SignalKey> stateBits;
  std::vector<SignalKey> topInputKeys;
  std::vector<SignalKey> topOutputKeys;
  std::vector<SignalKey> allObservedOutputs;
  std::vector<SignalKey> observedOutputs;
  std::vector<SignalKey> skippedStateBits;
  std::vector<SignalKey> skippedObservedOutputs;
  std::unordered_map<SignalKey, size_t, SignalKeyHash> inputVarByKey;
  // Synthetic state variables are allocated at or above this, past every
  // unknown-read variable a later dependency build may still publish.
  size_t syntheticVarFloor = 2;
  std::unordered_map<SignalKey, std::string, SignalKeyHash> displayNameByKey;
  // Name of the net on a state bit's output pin, when that net is named: the
  // parent instance path, the net name and the bit. Only a guess source for
  // register correspondence (netlist flows keep net names where they rename
  // or re-cluster instances); it never takes part in a proof.
  std::unordered_map<SignalKey, std::string, SignalKeyHash> outputNetNameByKey;
  // Range the source declares for the bus that net is a bit of: the most
  // and the least significant index.
  std::unordered_map<SignalKey, std::pair<int, int>, SignalKeyHash>
      outputNetRangeByKey;
  // Flip-flops whose output is the complement of the data they load, such as
  // a cell with `next_state : "!D"` read at its state pin. Like the names, a
  // guess source only: such a flop is proposed as the complement of the
  // register it is named after.
  std::unordered_set<SignalKey, SignalKeyHash> complementStoringStates;
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> observedOutputExprByKey;
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> nextStateExprByStateKey;
  // Read data of asynchronously read memories: the cell addressed in the current
  // step. The formula replaces the read-data variable everywhere and the
  // variable leaves the state.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> memoryReadExprByKey;
  std::unordered_map<SignalKey, bool, SignalKeyHash> initialStateValueByKey;
  // Variables proven during extraction to be pure routed clock carriers.
  // Downstream SEC matching can classify them with the top clock without
  // making any name-based assumption about internal sequential state.
  std::vector<size_t> clockCarrierVarIDs;
  std::vector<ClockCarrierClass> clockCarrierClasses;
  std::unordered_map<SignalKey, ClockEvent, SignalKeyHash> clockEventByStateKey;
  // Clock pins of the registers without a clock event: their clock is not a
  // recognized clock input, for example one that is also read as data.
  std::vector<BoolExpr*> unclassifiedClocks;
  // Clock inputs read as the edge of their domain in each step, sorted. Empty
  // when every step is an edge of all clocks. See docs/sec-clock-handling.md.
  std::vector<SignalKey> clockEdgeInputs;
  // Those of them with state on the falling edge, sorted: the input is the
  // level of the clock in the step, and the state bit clockLevelStateKey()
  // holds the level of the step before, the clock's level before the first
  // step as its initial value.
  std::vector<SignalKey> clockLevelInputs;
  // The flip-flops and memory cells that load on the falling edge of their
  // clock. Filled with clockEdgesAsInputs.
  std::vector<SignalKey> fallingEdgeStateKeys;
  // With clock edges as inputs, the model where every step is an edge of all
  // clocks, for a comparison with a design whose clocks differ.
  std::shared_ptr<const SequentialDesignModel> withoutClockEdges;
  // Whether a latch of the design is part of the model. What reads a latch
  // sees it by clock phase, so a value at the falling edge is not derived
  // from the step values of such a model.
  bool hasLatches = false;
  std::unordered_map<SignalKey, ConnectivitySkipInfo, SignalKeyHash>
      connectivitySkipInfoByKey;
  std::vector<ComplementedStateRelation> complementedStateRelations;
  std::vector<std::string> unsupportedReasons;

  // Extract the model from the given top design. Opaque per-output cones are
  // skipped; globally unsupported structures are recorded in unsupportedReasons.
  // clockEdgesAsInputs lets a cone that reads two clock domains be modeled
  // with the edges of each clock as inputs instead of skipped, and gives a
  // clock with state on its falling edge a step for each of its edges.
  // highImpedanceAsUnknown models a `1'bz` literal or a net without a driver
  // that logic reads as an unknown value instead of skipping the cone.
  static SequentialDesignModel extract(naja::NL::SNLDesign* top,
                                       const BoundaryPairs& pairs = {},
                                       size_t side = 0,
                                       bool clockEdgesAsInputs = false,
                                       bool highImpedanceAsUnknown = false);

  bool hasUnsupportedFeatures() const {
    return !unsupportedReasons.empty();
  }

  size_t coveredObservedOutputCount() const { return observedOutputs.size(); }
  size_t totalObservedOutputCount() const { return allObservedOutputs.size(); }

  // Key under which extract() publishes a selected leaf pin: an input pin as
  // an observed output, an output pin as an environment input.
  static SignalKey boundarySignalKey(const BoundaryPort& port);

  // First variable ID that no formula of this model uses.
  size_t nextSyntheticVarID() const;
  static SignalKey clockLevelStateKey(const SignalKey& clock);
  // This model without the state of fallingEdgeStateKeys and what reads it,
  // for a comparison in which every step is an edge of all clocks.
  SequentialDesignModel withoutFallingEdgeState() const;
};

}  // namespace KEPLER_FORMAL::SEC
