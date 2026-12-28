// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "BoolExpr.h"

namespace KEPLER_FORMAL::SEC {

// Parsed form of a property expression: either an atom or a
// parenthesized list, for example `(implies (leaf 0) (leaf 1))`.
struct PropertyTerm {
  bool isAtom = false;
  std::string atom;
  std::vector<PropertyTerm> items;
  // An `or` written `ways`: its sides are the ways one sequence can match.
  // Under clocks such a sequence stands for one without clocks, where `or`
  // has no rule on clocks (IEEE 1800-2017, Annex F.5.1.1 and F.5.2), so the
  // sides may be on different clocks.
  bool ways = false;

  // Operator name of a list, empty for an atom or a list that starts with a
  // nested list.
  const std::string& op() const;
};

// Throws std::invalid_argument when the text is not one well-formed term.
PropertyTerm parsePropertyTerm(const std::string& text);

// The clock that an attempt of `property` begins on, when that is a clock
// written inside of it and not the one around it (IEEE 1800-2017, 16.16.1):
// its `(clock ticks body)` or `(clock_gated ticks body)` term. Null when a
// part that is read first is on the clock around, or when two clocks lead.
const PropertyTerm* leadingClock(const PropertyTerm& property);

// One state bit of a property monitor. Every monitor bit starts at zero and
// its next value is `next`; the caller adds the reset and disable gating.
struct PropertyMonitorBit {
  size_t var = 0;
  BoolExpr* next = nullptr;
};

// Liveness part of a property: after a step where `trigger` is 1, `target`
// must be 1 in that step or in a later one. When `stay` is given there is a
// second way to meet it: from some step on `stay` is 1 in every step.
struct PropertyObligation {
  BoolExpr* trigger = nullptr;
  BoolExpr* target = nullptr;
  BoolExpr* stay = nullptr;
};

struct CompiledProperty {
  // Assertion and assumption view: 1 in a step where a violation is detected.
  // Cover view: 1 in a step where a match completes.
  BoolExpr* signal = nullptr;
  std::vector<PropertyMonitorBit> monitor;
  // Empty for a safety property. No finite trace violates an obligation, so
  // `signal` does not cover it: the caller checks it on infinite traces.
  std::vector<PropertyObligation> obligations;
  // Variables that are free in every step: the caller makes each one an
  // input of the model.
  std::vector<size_t> choices;
  // Non-empty when the property is outside the supported subset; signal and
  // monitor are then meaningless.
  std::string unsupportedReason;

  bool supported() const { return unsupportedReason.empty(); }
};

// Turns the temporal structure of a property into combinational logic over
// its Boolean leaves plus monitor state.
//
// Scope: safety properties with weak semantics on one clock, where one step
// of the model is one tick of that clock. Under `(clock_iff gate property)`
// only the steps where the gate holds are ticks. A new evaluation attempt
// starts in every tick. Sequences on the left of an implication are matched
// with one monitor bit per delay stage, so overlapping attempts share the
// bits. A sequence on the right of an implication is followed attempt by
// attempt: with exact delays and one final delay window, or, when its matches
// are of bounded length, with every alternative of the attempt. `intersect`,
// `within`, `first_match` and `and` of sequences are followed in that second
// way on both sides, up to a length of their matches. A sequence on the
// right whose matches have no upper bound on their length, or are long, is
// followed through the sets of places that its matches can be at, and on the
// left so are those four operators. Under `reject_on` every sequence is
// followed through places. Liveness comes from `s_eventually`, from the strong
// `until` forms and from a strong sequence that ends in an open delay window,
// returned as obligations. A property that these operator-by-operator
// monitors do not take (an operator with a property on each side, `not` of a
// property, a property under `s_eventually`, any strong sequence) is followed
// as a whole, through the parts of an attempt that are still open.
// `(recursive n body)` is an instance of a recursive property and
// `(call n)` a later use of that instance: the attempts that reach a call
// begin the body again. `(any p q ...)`, for a cover only, is hit when one of
// its properties is. An assertion that an attempt can violate by waiting
// for ever, in a form the obligations above do not cover, is followed for
// one attempt, chosen by a free variable. So is a cover of a property that
// holds by lasting for ever.
// Everything else is reported through unsupportedReason, never approximated.
class PropertyCompiler {
 public:
  using VarAllocator = std::function<size_t()>;

  PropertyCompiler(std::vector<BoolExpr*> leaves, VarAllocator allocateVar);

  // Violation detector for assert, assume and restrict.
  // `joined`: the property is put together from properties that were read
  // one by one before, so a negation in it is not one that the user wrote.
  CompiledProperty compileViolation(const PropertyTerm& property,
                                    bool joined = false);
  // Match detector for cover.
  CompiledProperty compileCover(const PropertyTerm& property);
  // Detector of an attempt of the property that is not vacuous. Not supported
  // when every attempt is. `leftSideOnly`: it is a match of the left side of
  // the implication that the property is.
  CompiledProperty compileNotVacuous(const PropertyTerm& property,
                                     bool& leftSideOnly);

 private:
  struct Unsupported {
    std::string reason;
  };

  BoolExpr* leaf(const PropertyTerm& term) const;
  bool isBoolean(const PropertyTerm& term) const;
  BoolExpr* boolean(const PropertyTerm& term) const;
  std::optional<std::vector<BoolExpr*>> fixedSteps(
      const PropertyTerm& sequence) const;

  BoolExpr* state(size_t var) const;
  BoolExpr* delayOne(BoolExpr* signal);
  BoolExpr* delayExact(BoolExpr* signal, size_t steps);
  BoolExpr* delayWindow(BoolExpr* signal, size_t low, size_t high, bool unbounded);

  BoolExpr* matchSequence(const PropertyTerm& sequence, BoolExpr* start);

  // A sequence whose matches are of bounded length, by length: for a length
  // n, entry c - 1 is 1 in a step when the last c steps begin a match of n
  // steps, whatever the n - c steps to come are. An attempt that began c - 1
  // steps ago reads its own state there, so the table serves every attempt.
  using LengthTable = std::map<size_t, std::vector<BoolExpr*>>;
  bool admitsEmpty(const PropertyTerm& sequence) const;
  std::optional<size_t> longestMatch(const PropertyTerm& sequence,
                                     size_t first = 1) const;
  size_t unrolledLength(const PropertyTerm& sequence, size_t first,
                        const std::string& what) const;
  BoolExpr* earlier(BoolExpr* signal);
  LengthTable joined(const LengthTable& left, size_t low, size_t high,
                     const LengthTable& right, size_t limit);
  LengthTable repeated(const LengthTable& operand, size_t low, size_t high,
                       size_t limit);
  LengthTable unroll(const PropertyTerm& sequence, size_t limit);
  LengthTable unrollConcat(const PropertyTerm& sequence, size_t first,
                           size_t limit);
  BoolExpr* matchBounded(const PropertyTerm& sequence, BoolExpr* start);
  BoolExpr* failBounded(const LengthTable& table, BoolExpr* start);
  // A sequence as an automaton that reads one step of the trace per edge.
  struct Automaton;
  size_t follow(Automaton& automaton,
                const PropertyTerm& sequence,
                size_t from,
                const std::vector<const PropertyTerm*>& held,
                size_t first = 1);
  size_t followBoth(Automaton& automaton,
                    const PropertyTerm& sequence,
                    size_t from,
                    const std::vector<const PropertyTerm*>& held);
  size_t followFirst(Automaton& automaton,
                     const PropertyTerm& operand,
                     size_t from,
                     const std::vector<const PropertyTerm*>& held);
  const PropertyTerm* leafTerm(size_t index);
  BoolExpr* failUnbounded(const PropertyTerm& sequence,
                          size_t first,
                          BoolExpr* start,
                          BoolExpr** matched = nullptr);
  BoolExpr* matchUnbounded(const PropertyTerm& sequence, BoolExpr* start);
  BoolExpr* failProperty(const PropertyTerm& property, BoolExpr* start);
  BoolExpr* failDirect(const PropertyTerm& property, BoolExpr* start);
  // A property as the parts of an attempt that are still open.
  struct Parts;
  BoolExpr* failByParts(const PropertyTerm& property, BoolExpr* start,
                        bool atTicks = false);
  BoolExpr* failOneAttempt(const PropertyTerm& property, BoolExpr* start);
  BoolExpr* holdOneAttempt(const PropertyTerm& property);
  BoolExpr* failNot(const PropertyTerm& operand, BoolExpr* start);
  bool matchesOnTop(const PropertyTerm& sequence);
  bool failsOnBottom(const PropertyTerm& property);
  BoolExpr* failSequence(const PropertyTerm& sequence, BoolExpr* start,
                         bool strong = false);
  BoolExpr* failWindow(BoolExpr* start, size_t low, size_t high,
                       const std::vector<BoolExpr*>& steps);

  // Parts of a property on another clock: (clock ticks part), or
  // (clock_gated ticks part) for ticks that may stop.
  struct ClockScope {
    BoolExpr* clock = nullptr;
    BoolExpr* guard = nullptr;
    bool endless = false;
  };
  ClockScope enterClock(const PropertyTerm& node);
  void leaveClock(const ClockScope& outer);
  void markBitClock(BoolExpr* clock);
  void addFreeBit(size_t var, BoolExpr* next);
  BoolExpr* clockOf(BoolExpr* token) const;
  void track(BoolExpr* token, BoolExpr* clock);
  BoolExpr* alignTo(BoolExpr* token, BoolExpr* from, BoolExpr* to);
  BoolExpr* here(BoolExpr* token);
  BoolExpr* nextStep(BoolExpr* token);
  BoolExpr* acrossClocks(BoolExpr* token, const PropertyTerm& element,
                         bool leading);
  PropertyTerm partOf(const PropertyTerm& sequence, size_t first, size_t end,
                      bool fromHere) const;
  void checkAcrossClocks(const PropertyTerm& sequence) const;
  [[noreturn]] void refuseAcrossClocks(const PropertyTerm& sequence) const;
  BoolExpr* clockOfOperand(const PropertyTerm& operand,
                           const PropertyTerm* around) const;
  // Whether `term` is an `and` or an `or` that joins two properties, where
  // `around` is the clock around it.
  bool joinsProperties(const PropertyTerm& term,
                       const PropertyTerm* around) const;
  // The term with a clocking event that is written on each operand of a
  // sequence operator moved in front of the operator.
  PropertyTerm liftClocks(const PropertyTerm& term) const;
  BoolExpr* matchClocked(const PropertyTerm& sequence, BoolExpr* start);
  BoolExpr* failClocked(const PropertyTerm& sequence, BoolExpr* start,
                        bool strong, BoolExpr** match);
  BoolExpr* failUnderClock(const PropertyTerm& node, BoolExpr* start,
                           bool property, bool strong, BoolExpr** match);
  BoolExpr* failOneWay(const PropertyTerm& part, BoolExpr* start, bool strong,
                       BoolExpr** match);
  CompiledProperty finishCover(BoolExpr* match);
  // What makes an attempt of the property not vacuous, as a property. No
  // value: every attempt is. `ticks` are the ticks of the clock of the
  // property when that clock may stop, and `begun` tells that the attempt
  // begins at one of them.
  std::optional<PropertyTerm> notVacuous(const PropertyTerm& property,
                                         const PropertyTerm* ticks,
                                         bool begun = true) const;
  // The property with every sequence that has no strength written made
  // strong, as a cover reads it. `around` is the clock around it.
  PropertyTerm strongInCover(const PropertyTerm& property,
                             const PropertyTerm* around) const;
  // The failure of the negation of the property: a hit of the property.
  CompiledProperty finishHit(PropertyTerm property);

  // An instance of a recursive property: the variable that stands for "an
  // attempt reaches a call of it in this step" while the property is
  // compiled, the attempts that do, each with the conditions it lives under,
  // and those conditions where the instance is written.
  using Around = std::tuple<BoolExpr*, BoolExpr*, BoolExpr*>;
  struct Recursion {
    size_t var = 0;
    bool defined = false;
    Around around;
    std::vector<std::pair<BoolExpr*, Around>> calls;
  };
  BoolExpr* resolveRecursions(BoolExpr* signal);

  const PropertyTerm& begin(const PropertyTerm& property, bool joined = false);
  bool mayStop() const;
  void strongBegins(BoolExpr* start) const;
  void leadingClocks(const PropertyTerm& term, BoolExpr* around,
                     std::set<BoolExpr*>& clocks, bool waits = false) const;
  BoolExpr* enter(const PropertyTerm& body, BoolExpr* start, BoolExpr* from,
                  bool property);
  std::vector<BoolExpr*>* beginWait(std::vector<BoolExpr*>& carried);
  void endWait(const std::vector<BoolExpr*>& carried,
               std::vector<BoolExpr*>* outer);
  BoolExpr* carryOne(BoolExpr* signal);
  BoolExpr* carryExact(BoolExpr* signal, size_t steps);
  CompiledProperty finish(BoolExpr* signal);

  std::vector<BoolExpr*> leaves_;
  // Terms that read one leaf, by the index of the leaf, for automata whose
  // edges ask for the values of leaves.
  std::map<size_t, PropertyTerm> leafTerms_;
  VarAllocator allocateVar_;
  std::vector<PropertyMonitorBit> monitor_;
  // The monitor bit that holds the last value of a signal, for `earlier`, by
  // the signal and the clock of the part that reads it.
  std::map<std::pair<BoolExpr*, BoolExpr*>, size_t> history_;
  std::vector<PropertyObligation> obligations_;
  // The variables that are free in every step.
  std::vector<size_t> choices_;
  // What is compiled is a hit of a property: the failure of its negation.
  bool hit_ = false;
  // 1 in a step where the property clock ticks: every step without a gate.
  BoolExpr* tick_ = BoolExpr::createTrue();
  // The ticks are those of a clock that never stops.
  bool endless_ = false;
  // What an attempt being compiled needs in a step to live through it: a tick
  // of the clock, the left side of an enclosing `throughout`, and no abort
  // condition.
  BoolExpr* guard_ = BoolExpr::createTrue();
  // Inside `reject_on`: every attempt that is under way must own a monitor bit.
  bool rejecting_ = false;
  // Monitor bits that hold no attempt under way for `reject_on`: of states
  // from which no match can be completed on what is still to come.
  std::set<size_t> notUnderWay_;
  // Asynchronous aborts under a clock that does not tick in every step: the
  // monitor bits and obligations of their operand, from `first` up to `end`,
  // and the condition that ends those attempts in any step.
  struct AbortScope {
    size_t firstBit = 0;
    size_t endBit = 0;
    size_t firstObligation = 0;
    size_t endObligation = 0;
    BoolExpr* condition = nullptr;
    bool reject = false;
  };
  std::vector<AbortScope> aborts_;
  // Failures seen outside the ticks of the clock, by `reject_on`.
  BoolExpr* betweenTicks_ = BoolExpr::createFalse();
  // The ticks of the clock of the part being compiled, whether they never
  // stop, and the guard without them: what an attempt needs in a step to
  // live through it whatever the clock.
  BoolExpr* clock_ = BoolExpr::createTrue();
  bool clockEndless_ = false;
  // While a strong operator under a clock that may stop is compiled: the
  // monitor bits that carry its attempts as they wait for ticks.
  std::vector<BoolExpr*>* waiting_ = nullptr;
  BoolExpr* conditions_ = BoolExpr::createTrue();
  // From the monitor bit or obligation at `first` on, until the next entry:
  // the ticks at which they move. A constant 1 for those that move in every
  // step.
  std::vector<std::pair<size_t, BoolExpr*>> bitClocks_;
  std::vector<std::pair<size_t, BoolExpr*>> obligationClocks_;
  // The signals that mark where attempts are, when they are not at the
  // ticks of the clock of the part being compiled: by signal, the ticks at
  // which they are, or a constant 1 for any step.
  std::map<BoolExpr*, BoolExpr*> tokenClock_;
  // A signal of nextStep, by the signal it is one step after.
  std::map<BoolExpr*, BoolExpr*> nextOf_;
  // The attempts that have waited for the first tick of a clock they
  // entered.
  std::set<BoolExpr*> entered_;
  std::map<std::tuple<BoolExpr*, BoolExpr*, BoolExpr*>, BoolExpr*> aligned_;
  std::map<std::pair<BoolExpr*, BoolExpr*>, BoolExpr*> nextSteps_;
  // What parts on other clocks report, already limited to the ticks of their
  // clock: violations for an assertion, matches for a cover.
  std::vector<BoolExpr*> elsewhere_;
  bool severalClocks_ = false;
  // The ticks of the property clock as they are written: none without a
  // clock.
  const PropertyTerm* tickTerm_ = nullptr;
  // While a property with a part on another clock is followed through its
  // open parts, an automaton reads every step of the model: the clock that
  // the steps of a sequence wait for, whether that clock may stop, and
  // whether some step read so far waits for a clock that may.
  bool everyStep_ = false;
  const PropertyTerm* stepClock_ = nullptr;
  bool stepStops_ = false;
  bool stepWaited_ = false;
  // The conditions of the asynchronous aborts around the attempt being
  // compiled: none of them holds in a step it lives through.
  BoolExpr* notAborted_ = BoolExpr::createTrue();
  // The instances of recursive properties, by their number in the term.
  std::map<size_t, Recursion> recursions_;
};

}  // namespace KEPLER_FORMAL::SEC
