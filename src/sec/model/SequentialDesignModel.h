// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "BoolExpr.h"
#include "NLDB0.h"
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

// Asynchronous clear and preset of a register: while `active` is 1 its output
// is `value`, whatever its clock does.
struct AsyncStateControl {  // LCOV_EXCL_LINE
  BoolExpr* active = nullptr;
  BoolExpr* value = nullptr;
};

// A register on a clock with a gate: the clock pin as built, with the clock in
// it, and the value that the register takes when the pin rises.
struct GatedClock {  // LCOV_EXCL_LINE
  BoolExpr* pin = nullptr;
  BoolExpr* data = nullptr;
};

// What the pins of a register or latch read, clocks included, as the design
// has them: the clock or the latch enable, the value that its storage takes,
// and the asynchronous clear and preset, null without one. `complemented`:
// the state bit shows the inverse of the storage.
struct StatePins {  // LCOV_EXCL_LINE
  BoolExpr* clock = nullptr;
  BoolExpr* data = nullptr;
  BoolExpr* clear = nullptr;
  BoolExpr* preset = nullptr;
  bool complemented = false;
  bool isLatch = false;
};

// A register or latch that the reader of the source marks as changing at
// another moment of a time step than the registers of the design (IEEE
// 1800-2017, 4.4.2). For a register: where an edge of the clock input counts,
// for a clock with a gate, the condition of its clocking event, and the value
// that it loads, without an asynchronous clear.
struct RegionUpdate {  // LCOV_EXCL_LINE
  naja::NL::NLDB0::UpdateRegion region =
      naja::NL::NLDB0::UpdateRegion::Design;
  BoolExpr* gate = nullptr;
  BoolExpr* condition = nullptr;
  BoolExpr* data = nullptr;
};

// One of the writes of a memory cell that several clocks write: at an edge of
// its clock, a clock input or a signal `pin` that rises, the cell takes `data`
// if `condition` is 1.
struct ClockedWrite {  // LCOV_EXCL_LINE
  std::optional<ClockEvent> event;
  BoolExpr* pin = nullptr;
  BoolExpr* condition = nullptr;
  BoolExpr* data = nullptr;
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
  // With `clockLevels`, the state bits that are bits of a memory with a write
  // port, and those that hold the data of a clocked read of one.
  std::unordered_set<SignalKey, SignalKeyHash> memoryCells;
  std::unordered_set<SignalKey, SignalKeyHash> memoryReadRegisters;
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
  // The clock inputs that write the memory cells of the model, sorted, and
  // whether a memory is also written on a clock that is not a clock input.
  std::vector<SignalKey> memoryClockDomains;
  bool memoryClockUnknown = false;
  // The clocks of the state that the model leaves out (skippedStateBits).
  std::set<SignalKey, SignalKeyLess> skippedStateClockDomains;
  // The edge that writes each memory cell, for a memory with one write clock.
  std::unordered_map<SignalKey, ClockEvent, SignalKeyHash> memoryClockEventByKey;
  // The next value of each register on the falling edge of a clock that also
  // has registers on the rising edge, as a formula of the values at that
  // falling edge. nextStateExprByStateKey has it as a formula of the values
  // of the step, which end with the rising edge.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash>
      nextStateAtFallingEdgeByKey;
  // Clock inputs, by display name, whose edges the design reads, and inputs
  // that only open latches of it, which are read as data. See clockInputs of
  // extract().
  std::vector<std::string> edgeClockInputs;
  std::vector<std::string> latchEnableInputs;
  // The clock inputs that open the latches the model reads through, sorted.
  std::vector<SignalKey> latchClockDomains;
  // The same clock pins by register: the register takes its next value on a
  // rising edge of the expression.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> clockExprByStateKey;
  // The registers with an asynchronous clear or preset. The next-state
  // formula already holds them, as of the next clock edge; this is their
  // effect between edges.
  std::unordered_map<SignalKey, AsyncStateControl, SignalKeyHash>
      asyncControlByStateKey;
  // The registers whose clock event has an enable. The next-state formula has
  // the gate as it is at the edge of the clock input; a gate can also open
  // while the clock has the level that it passes.
  std::unordered_map<SignalKey, GatedClock, SignalKeyHash> gatedClockByStateKey;
  // The latches of the model by variable: `value` is the data input, which the
  // latch follows while `active`, the enable with the clock in it, is 1. The
  // formulas of the two maps above, and of this one, read a latch by its
  // variable. The other formulas of the model have what the latch shows at the
  // clock edge in place of it, so the variable may have no state bit.
  std::unordered_map<size_t, AsyncStateControl> latchByVar;
  // With `clockLevels`, the pins of every register and latch.
  std::unordered_map<SignalKey, StatePins, SignalKeyHash> pinsByStateKey;
  // With `clockLevels`, what a register or latch shows in a step where that is
  // not its state bit alone: its clear or preset acts, or its latch is open.
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> shownStateExprByStateKey;
  // With `clockLevels`, the variables of the inputs after the step, by input
  // variable, until addInputLevels() (ClockLevels.h).
  std::unordered_map<size_t, size_t> inputVarAfterStep;
  // The registers and latches that change after those of the design. The
  // formulas read a latch by its variable.
  std::unordered_map<SignalKey, RegionUpdate, SignalKeyHash>
      regionUpdateByStateKey;
  // With `clockEdgesApart`, the cells of a memory that several clocks write,
  // with their writes in the order of the write ports.
  std::unordered_map<SignalKey, std::vector<ClockedWrite>, SignalKeyHash>
      writesByMemoryCell;
  // The inputs that addInputLevels() gave a state bit for their value before
  // the step, clockLevelStateKey().
  std::vector<SignalKey> clockLevelInputs;
  // Whether a latch of the design is part of the model. What reads a latch
  // sees it by clock phase, so a value at the falling edge is not derived
  // from the step values of such a model.
  bool hasLatches = false;
  // Whether a memory has write ports on both edges of one clock, or behind
  // different gates.
  bool hasMemoryOnSeveralEdges = false;
  std::unordered_map<SignalKey, ConnectivitySkipInfo, SignalKeyHash>
      connectivitySkipInfoByKey;
  std::vector<ComplementedStateRelation> complementedStateRelations;
  std::vector<std::string> unsupportedReasons;

  // Extract the model from the given top design. Opaque per-output cones are
  // skipped; globally unsupported structures are recorded in unsupportedReasons.
  // With `clockLevels` a step is a moment in which top inputs may change,
  // clocks included, instead of a clock cycle (ClockLevels.h). Memories are
  // then left out.
  // With `clockEdgesApart`, the next value of every register reads the
  // values of the current step, whatever its clock edge, and a register that
  // reads another clock domain is kept: the caller then decides in which
  // step each clock edge happens.
  // `clockInputs` names top inputs whose edges are read outside this design,
  // by the other design or by a property: such an input is a clock also where
  // the design only opens latches with it.
  // highImpedanceAsUnknown models a `1'bz` literal or a net without a driver
  // that logic reads as an unknown value instead of skipping the cone.
  static SequentialDesignModel extract(naja::NL::SNLDesign* top,
                                       const BoundaryPairs& pairs = {},
                                       size_t side = 0,
                                       bool clockLevels = false,
                                       bool clockEdgesApart = false,
                                       const std::vector<std::string>&
                                           clockInputs = {},
                                       bool highImpedanceAsUnknown = false);

  // Whether some state changes in both phases of its one clock, which a step
  // of one clock cycle does not show whole.
  bool hasStateOfBothPhases() const {
    return hasLatches || hasMemoryOnSeveralEdges;
  }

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
  // Whether the state bit stands for an `x` literal, a net without a driver or a
  // read outside its vector: it has no register, and its name is a number.
  static bool isUnknownConstant(const SignalKey& key);
  // Whether it stands for what a memory gives outside its rows, or for an x in
  // the word that its reset loads: each design has its own.
  static bool isUnknownOfMemory(const SignalKey& key);
  // Whether it stands for what a memory gives outside its rows.
  static bool isUnknownOutsideRows(const SignalKey& key);
  // The state bit of startAtAnyLevel() (ClockLevels.h): 0 in the first step.
  static SignalKey begunStateKey();
};

}  // namespace KEPLER_FORMAL::SEC
