// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <functional>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "BoolExpr.h"
#include "model/SequentialDesignModel.h"

namespace KEPLER_FORMAL::SEC {

// What changes the registers of a design in the time step of a clock edge or
// of a new input value.
//
// A block with `posedge rst` in its event control runs when that signal
// rises, at whatever time (IEEE 1800-2017, 9.4.2), so the register has its
// reset value from then on and not from the next clock edge on (FIRRTL
// specification, "Registers with Reset"; Gisselquist, "Formally Verifying an
// Asynchronous Reset", zipcpu.com, 2018). The same goes for a clock that logic
// or another register makes: its edge comes in the time step of the change that
// makes it, after that change. A step of the checked model ends just before a
// clock edge: what it shows are the values after every such event.
//
// The events are applied in rounds, each one on the values that the round
// before has left, until nothing changes: the zero-delay iterations of a
// simulator (IEEE 1800-2017, 4.4 and 4.5; Lööw, "The Simulation Semantics of
// Synthesisable Verilog", arXiv 2502.19348, 2025, section 4.1; for the clocks
// that registers and gates make, Celox documentation, "Runtime Semantics",
// "Cascaded clocks" and "Gated clocks"). An event comes a round after those
// whose registers it reads, so the number of rounds is known beforehand. A
// clear with a constant value may also read its own register. A latch is a
// wire while it is open and holds its value otherwise, in each round (Paykin,
// Huffman, Zimmerman and Beerel, "Formal Verification of Flow Equivalence in
// Desynchronized Designs", arXiv 2004.10655, 2020, section III.B, definitions
// 4 and 5).
//
// A time step has more than one part (4.4.2). The registers and latches of the
// design settle first. Then the signals of a clocking block take the values
// from before the time step (14.4 and 14.13), and the registers of a block
// that waits for that clocking block read what is there now. A checker changes
// last (17.5 and 17.7.3). After each part the events of the design go on from
// what it has changed.
class RegisterEvents {
 public:
  using Expressions = std::unordered_map<size_t, BoolExpr*>;

  // `driven` are the inputs that the check gives a value itself, and
  // `sequence` the state bits of its reset sequence, all 0 in the first step.
  // With `clockIsSignal` a step ends with a change of any clock, and a clock
  // is read as the signal that it is. Otherwise a step is one cycle of the
  // one clock.
  RegisterEvents(const SequentialDesignModel& model, const Expressions& driven,
                 const std::unordered_set<size_t>& sequence,
                 bool clockIsSignal);

  // The value that a register shows from the first step on, whatever it
  // starts with: its clear is active there for certain.
  std::optional<bool> startValue(size_t var) const;

  // Before anything below: what makes a new state bit for the values of
  // keptValues() and, with the clocks as signals, the level of each clock in
  // the next step by its variable.
  void setClocks(const Expressions& nextLevels,
                 const std::function<size_t(const std::string&)>& newState);

  // Replaces what a register shows in a step where an event of that step
  // changes it. `shown` has the variables that show something else than their
  // state bit, and `started` is 0 in the first step only.
  void show(Expressions& shown, BoolExpr* started) const;

  // The next values of the registers, over what they show in the step. With
  // one clock a register is left out when the model has its next value as it
  // is.
  // `started` is 0 in the first step only.
  Expressions nextValues(BoolExpr* started);
  // The next values of the state bits that `newState` has made, after
  // nextValues().
  const Expressions& keptValues() const { return keptValues_; }
  // The values at the falling edge of the one clock, for the registers that
  // change after the values of the step were read.
  Expressions valuesAtFallingEdge(BoolExpr* started) const;

  // Why the values that `roots` depend on are not known, if they are not.
  std::optional<std::string> problem(
      const std::vector<BoolExpr*>& roots) const;

  // With one clock: whether a register that `root` depends on changes with
  // the level of the clock and not only at an edge of it, as one whose clear
  // reads the clock does, also through the registers of other events (IEEE
  // 1800-2017, 9.4.2). Without `root`: whether the design has such a
  // register. A step of one clock cycle does not show every value of it.
  bool followsClockLevel(const BoolExpr* root = nullptr) const;

 private:
  // A value that may be unknown: where it is 1, and where it is 0, for
  // certain (IEEE 1800-2017, 11.4.8, tables of the operators).
  struct Value {
    BoolExpr* one = nullptr;
    BoolExpr* zero = nullptr;
  };
  using Values = std::unordered_map<size_t, Value>;

  // The one clock is high or low. With the clocks as signals it is Low, and a
  // formula is the same for both.
  enum class Clock { High, Low };
  struct Formula {
    BoolExpr* high = nullptr;
    BoolExpr* low = nullptr;
    BoolExpr* at(Clock clock) const {
      return clock == Clock::High ? high : low;
    }
  };

  // The parts of a time step, in their order.
  enum class Part { Design, Sample, ClockingEvent, Checker };

  // What a formula reads, also through latches.
  struct Reads {
    std::vector<size_t> registers;
    // The inputs that the check leaves free.
    std::vector<size_t> inputs;
    std::vector<size_t> latches;
    bool clock = false;
    bool sequence = false;
    // Something that the model has left out.
    bool unknown = false;
    void add(const Reads& other);
  };

  // A signal that changes registers: one that clears or presets them while it
  // is 1, or a clock that is not a clock input, when it rises.
  struct Event {
    Formula signal;
    bool isClock = false;
    // Whether a register of a checker is among its registers.
    bool ofChecker = false;
    std::vector<size_t> registers;
    // The registers that the signal reads, or a value that a clear gives.
    std::vector<size_t> reads;
    // The inputs that it reads, and for a clock the other ones that its
    // registers read next to one of these.
    std::vector<size_t> inputs;
    std::vector<size_t> otherInputs;
    // The latches that it reads, also through other latches.
    std::vector<size_t> latches;
    bool readsClock = false;
    // Whether it follows an input that the check leaves free, also through
    // the registers of other events.
    bool followsInput = false;
    // Whether the start values of the registers alone make a clear active: it
    // has then no edge in the first step.
    bool activeBefore = false;
    // The number of rounds after which it does not change any more.
    size_t rounds = 1;
    // In the first step, for a clear.
    BoolExpr* activeAtStart = nullptr;
    // The state bit with the value of the signal before the inputs change.
    std::optional<size_t> before;
  };
  // One of the writes of a memory cell that several clocks write: on a clock
  // that is an event, or on an edge of a clock input.
  struct Write {
    std::optional<size_t> clock;
    size_t input = 0;
    bool rising = true;
    Formula condition;
    Formula data;
  };
  struct Register {
    Part part = Part::Design;
    std::optional<size_t> clear;
    // The value that the clear gives.
    Formula value;
    // The clock, when it is not a clock input.
    std::optional<size_t> clock;
    // The value that an edge of the clock gives. A register that changes after
    // those of the design has it for a clock input too, with what the edge
    // counts for: the gate of the clock, and the condition of the event.
    Formula data;
    Formula gate;
    Formula condition;
    std::vector<Write> writes;
    // The registers that an edge which is an event reads.
    std::vector<size_t> reads;
    // The state bits with those values before the inputs change.
    std::optional<size_t> dataBefore;
    std::optional<size_t> conditionBefore;
    // Whether its clock and its data, or the condition, read the same input.
    bool readsInputOfClock = false;
    // Whether an event or what its edge loads reads it, or the value of its
    // clear is no constant.
    bool followed = false;
  };
  struct Latch {
    size_t var = 0;
    Formula open;
    Formula data;
    std::vector<size_t> reads;
    bool ofChecker = false;
    // Whether it reads a latch that comes after it in the order: one that is
    // never open together with it.
    bool readsLater = false;
  };
  // By register that changes after those of the design: where its clocking
  // event has come, and its block has yet to run.
  using Edges = std::map<size_t, BoolExpr*>;
  struct Settled {
    Values values;
    // By event: where a clear has been active in one of the rounds, and the
    // last value of the signal.
    std::vector<BoolExpr*> active;
    std::vector<BoolExpr*> levels;
  };
  // The values before the time step, and the level of the clock.
  struct Before {
    const Values& values;
    Clock clock;
  };

  class TimeStep;

  static Value known(BoolExpr* expr);
  static Value choose(BoolExpr* condition, const Value& then,
                      const Value& otherwise);
  static Value evaluate(BoolExpr* root, const Values& values,
                        std::unordered_map<BoolExpr*, Value>& memo);
  static Value valueIn(const Values& values, size_t var);

  void collect(const Expressions& driven,
               const std::unordered_set<size_t>& sequence);
  // The clear and the clocks of a register that are events.
  static std::vector<size_t> eventsOf(const Register& reg);
  void countRounds();
  // Whether the later parts of a time step make a difference.
  bool needsParts() const;
  void settleStart(const std::unordered_set<size_t>& sequence);
  void spreadProblems();
  bool changesAtFallingEdge(size_t var) const;
  bool changesLater(size_t var) const;

  // The latches at a level of the clock, over the registers in `values`. Those
  // of a checker keep their value without `checkers`.
  void followLatches(Clock clock, bool checkers, Values& values,
                     std::unordered_map<BoolExpr*, Value>& memo) const;
  // The signal of each event as an edge of the one clock finds it, which gives
  // the clock the level `clock`.
  std::vector<BoolExpr*> levelsAt(Clock clock, const Before& before) const;
  // The registers that change after those of the design and have their event
  // at the rising or at the falling edge of the one clock.
  Edges edgesOfClock(bool falling, const Before& before) const;
  // The values when nothing changes any more, for registers that begin with
  // `first`: a variable that `first` leaves out stands for itself. Only the
  // events in `active` take part. `levels` has the signal of each event as it
  // was. Without `before` it is the time step in which the inputs change, and
  // the state bits of setClocks() have the values from before it.
  Settled settle(const Values& first, Clock clock,
                 const std::vector<bool>& active,
                 std::vector<BoolExpr*> levels, const Before* before,
                 Edges edges = {}) const;
  // The registers and latches after an edge that has given the registers
  // `values`. A latch that reads the clock, and a clear that does, are awake
  // as soon as the clock has its new level, when the registers still have the
  // values `before`.
  void applyLevel(const Values& before, Clock clock, Values& values) const;
  Values latchesOfStep() const;
  Values afterRisingEdge() const;
  // The clears that the rising edge of the one clock leaves as they are, and
  // that read a register: after that edge of the first step each of them has
  // had no edge yet.
  std::vector<bool> waitsAtFirstRisingEdge() const;
  Settled settleRisingEdge(const std::vector<bool>& active) const;
  // The values that the falling edge of the one clock finds.
  Values atFallingEdge(BoolExpr* started) const;
  Expressions nextValuesOfOneClock(BoolExpr* started);
  void keepBefore(const Settled& settled);

  const SequentialDesignModel& model_;
  const bool clockIsSignal_;
  std::vector<Event> events_;
  std::unordered_map<size_t, Register> registers_;
  // The latches that the events read, or that may open or close between two
  // clock edges, each one after those that it reads itself while it is open.
  std::vector<Latch> latches_;
  // Their variables: false while the latches that one reads are put there.
  std::unordered_map<size_t, bool> isPlaced_;
  // The state bits by variable, and their variables in the order of the
  // model.
  std::unordered_map<size_t, const SignalKey*> stateByVar_;
  std::vector<size_t> states_;
  Values start_;
  // What carries the one clock, at either level of it.
  Expressions whileHigh_;
  Expressions whileLow_;
  // With the clocks as signals: their levels in the next step.
  Expressions nextLevels_;
  Expressions keptValues_;
  // The state bits with the values of inputs before they change.
  std::map<size_t, size_t> inputBefore_;
  // The most times that a checker can change in a time step.
  size_t checkerTurns_ = 0;
  // Whether a checker has something that changes without a clock edge.
  bool hasCheckers_ = false;
  bool readsState_ = false;
  bool readsClock_ = false;
  bool hasClocks_ = false;
  // Whether nextValues() applies the events of the clock edges, so that the
  // step after shows those of the inputs only.
  bool settlesNext_ = false;
  // The events that show() applies.
  std::vector<bool> stepEvents_;
  std::unordered_map<size_t, std::string> problems_;
};

}  // namespace KEPLER_FORMAL::SEC
