// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "model/ClockLevels.h"

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "clocks/SecClockModel.h"
#include "common/BoolExprUtils.h"

namespace KEPLER_FORMAL::SEC {
namespace {

BoolExpr* choose(BoolExpr* condition, BoolExpr* whenTrue, BoolExpr* whenFalse) {
  return BoolExpr::Or(BoolExpr::And(condition, whenTrue),
                      BoolExpr::And(BoolExpr::Not(condition), whenFalse));
}

bool isFalse(BoolExpr* expr) { return expr == BoolExpr::createFalse(); }
bool isTrue(BoolExpr* expr) { return expr == BoolExpr::createTrue(); }

// What every signal shows before a step and after it.
//
// The parts, each a function of the values before and after the step:
// - A flip-flop takes the data from before the step if its clock pin was 0 and
//   is 1 after it, and otherwise keeps its value (Melham, "Formalizing
//   abstraction mechanisms for hardware verification in higher order logic",
//   Technical Report UCAM-CL-TR-201, University of Cambridge, 1990, section
//   3.1.3). One on the falling edge is the same behind an inverter (Cheng,
//   ACM TODAES 1(4), 1996, section 2.1).
// - With an asynchronous clear it is 0 while the clear is active (Melham,
//   figure 6.7), with a preset 1 while that one is (Smrcka, Rehak, Vojnar,
//   Safranek, Matousek and Rehak, "Verifying VHDL Designs with Multiple Clocks
//   in SMV", FMICS 2006, section 3).
// - A latch shows its data while it is open and otherwise keeps its value
//   (Khasidashvili and Hanna, ENTCS 89(4), 2003, example 2.1; Kaiss and
//   others, ICCD 2006, section II).
// - Parts that are wired together hold together (Melham, section 3.2.1).
//
// A signal can be reached from itself within one step: the latch of a clock
// gate reads a register that the gate clocks. The equations above make the new
// values a circuit of gates whose inputs are the inputs of the design and the
// values from before the step (Khasidashvili and Hanna, section 2), here one
// with a cycle. Fixing some of its inputs to 0 or 1 opens the cycle, and the
// piece without a cycle that is left computes what the circuit does for these
// inputs; the pieces together make an equivalent circuit without a cycle
// (Edwards, "Making Cyclic Circuits Acyclic", DAC 2003, section 3; Neiroukh,
// Edwards and Song, "Transforming Cyclic Circuits Into Acyclic Equivalents",
// IEEE TCAD 27(10), 2008, sections IV and VII). The inputs fixed here are the
// levels of the clocks, one by one, and the pieces for 0 and for 1 are joined
// by the Shannon expansion (Bryant, "Graph-based algorithms for Boolean
// function manipulation", IEEE Transactions on Computers 35(8), 1986, section
// 1.1). If a piece still has a cycle, the signal has no value here, and what
// depends on it is left out.
class StepValues {
 public:
  // Before the step, after it, and between the two: the inputs have changed
  // and no flip-flop has yet.
  enum class Moment { Before, Between, After };

  explicit StepValues(SequentialDesignModel& model) : model_(model) {
    for (const auto& key : model.environmentInputs) {
      inputs_.insert(model.inputVarByKey.at(key));
    }
    std::map<size_t, size_t> readers;
    for (const auto& key : model.stateBits) {
      const auto pinsIt = model.pinsByStateKey.find(key);
      if (pinsIt == model.pinsByStateKey.end() ||
          model.connectivitySkipInfoByKey.contains(key)) {
        continue;
      }
      pinsByVar_.emplace(model.inputVarByKey.at(key), &pinsIt->second);
      for (const auto var : pinsIt->second.clock->getSupportVars()) {
        readers[var] += inputs_.contains(var) ? 1 : 0;
      }
    }
    // The levels to go through, the input that most clock pins read first.
    constexpr size_t kLevels = 6;
    std::vector<std::pair<size_t, size_t>> ordered;
    for (const auto& [var, count] : readers) {
      if (count != 0) {
        ordered.emplace_back(var, count);
      }
    }
    std::stable_sort(ordered.begin(), ordered.end(),
                     [](const auto& a, const auto& b) { return a.second > b.second; });
    ordered.resize(std::min(ordered.size(), kLevels));
    for (const auto& [var, _] : ordered) {
      levels_.push_back(var);
    }
    nextVar_ = model.nextSyntheticVarID();
    for (const auto& [_, var] : model.inputVarAfterStep) {
      nextVar_ = std::max(nextVar_, var + 1);
    }
  }

  // The value of `expr` before the step, or after it. Null where a signal
  // that it reads has none.
  BoolExpr* before(BoolExpr* expr) { return settled(expr, Moment::Before); }
  BoolExpr* after(BoolExpr* expr) { return settled(expr, Moment::After); }

  // The value of the state bit `var` that the step after this one reads: of a
  // register without what its clear or preset then does, which before() adds.
  BoolExpr* kept(size_t var) {
    const auto pinsIt = pinsByVar_.find(var);
    if (pinsIt == pinsByVar_.end() || pinsIt->second->isLatch) {
      return before(BoolExpr::Var(var));
    }
    const StatePins& pins = *pinsIt->second;
    BoolExpr* held = before(BoolExpr::Var(var));
    BoolExpr* pinBefore = before(pins.clock);
    BoolExpr* pinAfter = after(pins.clock);
    BoolExpr* data = before(pins.data);
    if (held == nullptr || pinBefore == nullptr || pinAfter == nullptr || data == nullptr) {
      return nullptr;
    }
    return choose(BoolExpr::And(BoolExpr::Not(pinBefore), pinAfter),
                  pins.complemented ? BoolExpr::Not(data) : data, held);
  }

  // Whether the clock pin or the enable of the state bit `var` can move
  // because another register changes in the same step, in a way that the rules
  // above do not follow: they see the pin before and after the step, and the
  // data from before it. In Verilog such a register takes the data that the
  // other registers of the step have changed already.
  bool movedByRegister(size_t var) {
    const auto pinsIt = pinsByVar_.find(var);
    if (pinsIt == pinsByVar_.end()) {
      return false;
    }
    const StatePins& pins = *pinsIt->second;
    if (pins.isLatch) {
      return movedByRegister(var, pins, Given(levels_.size(), '-'), 0);
    }
    const auto [it, isNew] = movedPins_.try_emplace({pins.clock, pins.clear, pins.preset}, false);
    if (isNew) {
      it->second = movedByRegister(var, pins, Given(levels_.size(), '-'), 0);
    }
    return it->second;
  }

  // Whether the flip-flop `var` reads an input as data that also moves its
  // clock pin, and takes another value for it. The rule above gives it the
  // level from before the edge; in Verilog it reads the one after it.
  bool readsOwnClock(size_t var) {
    const auto pinsIt = pinsByVar_.find(var);
    if (pinsIt == pinsByVar_.end() || pinsIt->second->isLatch) {
      return false;
    }
    const StatePins& pins = *pinsIt->second;
    const auto clockReads = pins.clock->getSupportVars();
    std::unordered_map<size_t, BoolExpr*> seen;
    bool reads = false;
    for (const auto read : pins.data->getSupportVars()) {
      if (read < 2) {
        continue;
      }
      const bool own = inputs_.contains(read) && clockReads.contains(read);
      reads = reads || own;
      BoolExpr* value = own ? input(read, Moment::After) : before(BoolExpr::Var(read));
      if (value == nullptr) {
        return false;  // a loop, left out for that
      }
      seen.emplace(read, value);
    }
    BoolExpr* pinBefore = before(pins.clock);
    BoolExpr* pinAfter = after(pins.clock);
    BoolExpr* data = before(pins.data);
    if (!reads || pinBefore == nullptr || pinAfter == nullptr || data == nullptr) {
      return false;
    }
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    return isBoolFormulaSatisfiable(
        BoolExpr::And(BoolExpr::And(BoolExpr::Not(pinBefore), pinAfter),
                      BoolExpr::Xor(data, substituteBoolExprVariableExpressions(
                                              pins.data, seen, memo))),
        Config::SolverType::KISSAT);
  }

 private:
  // The evaluation with some clock levels given, by input variable.
  struct Pass {
    std::unordered_map<size_t, BoolExpr*> given;
    std::unordered_map<BoolExpr*, BoolExpr*> givenMemo;
    // Null for a signal without a value.
    std::unordered_map<size_t, BoolExpr*> values;
    std::unordered_map<size_t, BoolExpr*> known;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    std::unordered_set<size_t> open;
  };
  // Two bits for each of levels_: whether it is given, and its value.
  using Given = std::vector<char>;

  bool movedByRegister(size_t var, const StatePins& pins, Given given, size_t level) {
    BoolExpr* between = evaluate(pins.clock, Moment::Between, passFor(Moment::Between, given));
    BoolExpr* after = evaluate(pins.clock, Moment::After, passFor(Moment::After, given));
    if (between != nullptr && between == after) {
      return false;
    }
    const auto reads = [&](BoolExpr* expr, size_t input) {
      return expr == nullptr || expr->getSupportVars().contains(input);
    };
    for (; level != levels_.size(); ++level) {
      const size_t input = this->input(levels_[level], Moment::After)->getId();
      if (reads(between, input) || reads(after, input)) {
        break;
      }
    }
    if (level != levels_.size()) {
      given[level] = '1';
      if (movedByRegister(var, pins, given, level + 1)) {
        return true;
      }
      given[level] = '0';
      return movedByRegister(var, pins, given, level + 1);
    }
    BoolExpr* held = before(pins.isLatch ? BoolExpr::Var(var) : pins.clock);
    BoolExpr* data = pins.isLatch
                         ? evaluate(pins.data, Moment::Between, passFor(Moment::Between, given))
                         : held;
    if (between == nullptr || after == nullptr || held == nullptr || data == nullptr) {
      return false;  // a loop: it has no value and is left out for that
    }
    // A latch that closes must keep what it had before the step. The pin of a
    // flip-flop must not rise after the registers have changed, and a rise
    // before that must last, unless the register is cleared or preset anyway.
    BoolExpr* moved =
        pins.isLatch
            ? BoolExpr::And(BoolExpr::And(between, BoolExpr::Not(after)),
                            BoolExpr::Xor(pins.complemented ? BoolExpr::Not(data) : data, held))
            : BoolExpr::Or(BoolExpr::And(BoolExpr::Not(between), after),
                           BoolExpr::And(BoolExpr::And(BoolExpr::Not(held), between),
                                         BoolExpr::Not(after)));
    for (BoolExpr* control : {pins.clear, pins.preset}) {
      if (control == nullptr || pins.isLatch) {
        continue;
      }
      BoolExpr* active = evaluate(control, Moment::After, passFor(Moment::After, given));
      if (active == nullptr) {
        return false;
      }
      moved = BoolExpr::And(moved, BoolExpr::Not(active));
    }
    return isBoolFormulaSatisfiable(moved, Config::SolverType::KISSAT);
  }

  BoolExpr* settled(BoolExpr* expr, Moment moment) {
    auto& memo = settled_[static_cast<size_t>(moment)];
    if (const auto it = memo.find(expr); it != memo.end()) {
      return it->second;
    }
    BoolExpr* value = settle(expr, moment, Given(levels_.size(), '-'), 0);
    memo.emplace(expr, value);
    return value;
  }

  BoolExpr* settle(BoolExpr* expr, Moment moment, Given given, size_t level) {
    if (BoolExpr* value = evaluate(expr, moment, passFor(moment, given))) {
      return value;
    }
    if (level == levels_.size()) {
      return nullptr;
    }
    given[level] = '1';
    BoolExpr* high = settle(expr, moment, given, level + 1);
    if (high == nullptr) {
      return nullptr;
    }
    given[level] = '0';
    BoolExpr* low = settle(expr, moment, given, level + 1);
    return low == nullptr ? nullptr : choose(input(levels_[level], moment), high, low);
  }

  Pass& passFor(Moment moment, const Given& given) {
    auto [it, isNew] = passes_.try_emplace({moment, given});
    if (isNew) {
      for (size_t i = 0; i < levels_.size(); ++i) {
        if (given[i] != '-') {
          it->second.given.emplace(levels_[i], given[i] == '1' ? BoolExpr::createTrue()
                                                               : BoolExpr::createFalse());
        }
      }
    }
    return it->second;
  }

  // The variable of the input `var`, before the step or once it has changed.
  BoolExpr* input(size_t var, Moment moment) {
    if (moment == Moment::Before) {
      return BoolExpr::Var(var);
    }
    const auto [it, isNew] = model_.inputVarAfterStep.try_emplace(var, nextVar_);
    nextVar_ += isNew ? 1 : 0;
    return BoolExpr::Var(it->second);
  }

  BoolExpr* evaluate(BoolExpr* expr, Moment moment, Pass& pass) {
    if (pass.given.size() != 0) {
      expr = substituteBoolExprVariableExpressions(expr, pass.given, pass.givenMemo);
    }
    for (const auto var : expr->getSupportVars()) {
      if (var >= 2 && valueOf(var, moment, pass) == nullptr) {
        return nullptr;
      }
    }
    return substituteBoolExprVariableExpressions(expr, pass.known, pass.memo);
  }

  BoolExpr* valueOf(size_t var, Moment moment, Pass& pass) {
    if (const auto it = pass.values.find(var); it != pass.values.end()) {
      return it->second;
    }
    if (!pass.open.insert(var).second) {
      return nullptr;  // reached from itself
    }
    BoolExpr* value = nullptr;
    if (inputs_.contains(var)) {
      const auto givenIt = pass.given.find(var);
      value = givenIt == pass.given.end() ? input(var, moment) : givenIt->second;
    } else if (const auto pinsIt = pinsByVar_.find(var); pinsIt != pinsByVar_.end()) {
      value = pinsIt->second->isLatch ? latch(var, *pinsIt->second, moment, pass)
                                      : flipFlop(var, *pinsIt->second, moment, pass);
    } else {
      value = BoolExpr::Var(var);  // unknown for good, or left out already
    }
    pass.open.erase(var);
    pass.values.emplace(var, value);
    if (value != nullptr) {
      pass.known.emplace(var, value);
    }
    return value;
  }

  BoolExpr* latch(size_t var, const StatePins& pins, Moment moment, Pass& pass) {
    BoolExpr* open = evaluate(pins.clock, moment, pass);
    if (open == nullptr) {
      return nullptr;
    }
    BoolExpr* held =
        moment == Moment::Before ? BoolExpr::Var(var) : before(BoolExpr::Var(var));
    if (isFalse(open)) {
      return held;
    }
    BoolExpr* data = evaluate(pins.data, moment, pass);
    if (data == nullptr || (held == nullptr && !isTrue(open))) {
      return nullptr;
    }
    data = pins.complemented ? BoolExpr::Not(data) : data;
    return isTrue(open) ? data : choose(open, data, held);
  }

  BoolExpr* flipFlop(size_t var, const StatePins& pins, Moment moment, Pass& pass) {
    if (moment == Moment::Between) {
      return before(BoolExpr::Var(var));
    }
    BoolExpr* clear = pins.clear == nullptr ? BoolExpr::createFalse()
                                            : evaluate(pins.clear, moment, pass);
    BoolExpr* preset = pins.preset == nullptr ? BoolExpr::createFalse()
                                              : evaluate(pins.preset, moment, pass);
    if (clear == nullptr || preset == nullptr) {
      return nullptr;
    }
    BoolExpr* held = BoolExpr::Var(var);
    if (moment == Moment::After && !isTrue(clear) && !isTrue(preset)) {
      held = before(held);
      BoolExpr* pinAfter = evaluate(pins.clock, Moment::After, pass);
      BoolExpr* pinBefore = before(pins.clock);
      if (held == nullptr || pinAfter == nullptr || pinBefore == nullptr) {
        return nullptr;
      }
      BoolExpr* rises = BoolExpr::And(BoolExpr::Not(pinBefore), pinAfter);
      if (!isFalse(rises)) {
        BoolExpr* data = before(pins.data);
        if (data == nullptr) {
          return nullptr;
        }
        held = choose(rises, pins.complemented ? BoolExpr::Not(data) : data, held);
      }
    }
    BoolExpr* cleared = pins.complemented ? BoolExpr::createTrue() : BoolExpr::createFalse();
    return choose(preset, BoolExpr::Not(cleared), choose(clear, cleared, held));
  }

  SequentialDesignModel& model_;
  std::unordered_set<size_t> inputs_;
  std::unordered_map<size_t, const StatePins*> pinsByVar_;
  std::vector<size_t> levels_;
  std::map<std::pair<Moment, Given>, Pass> passes_;
  std::unordered_map<BoolExpr*, BoolExpr*> settled_[3];
  std::map<std::array<BoolExpr*, 3>, bool> movedPins_;
  size_t nextVar_ = 0;
};

// A control pin tied to its inactive level is no control.
void dropTiedOffControls(StatePins& pins) {
  for (BoolExpr** control : {&pins.clear, &pins.preset}) {
    if (*control != nullptr && isFalse(*control)) {
      *control = nullptr;
    }
  }
}

}  // namespace

void applyClockLevels(SequentialDesignModel& model) {
  const auto leaveOut = [&](const SignalKey& key, ConnectivitySkipOrigin origin,
                            const std::string& detail) {
    model.connectivitySkipInfoByKey.emplace(key, ConnectivitySkipInfo{origin, detail});
  };
  // Every variable of the model, and the state bits among them that stay
  // unknown for good: they have no pins.
  std::unordered_set<size_t> modelled;
  std::unordered_set<size_t> unknown;
  for (const auto* keys : {&model.environmentInputs, &model.stateBits}) {
    for (const auto& key : *keys) {
      modelled.insert(model.inputVarByKey.at(key));
    }
  }
  const auto readsOutside = [&](BoolExpr* expr) {
    const auto reads = expr == nullptr ? std::set<size_t>{} : expr->getSupportVars();
    return std::any_of(reads.begin(), reads.end(),
                       [&](const auto var) { return var >= 2 && !modelled.contains(var); });
  };
  std::unordered_set<size_t> stateVars;
  for (const auto& key : model.stateBits) {
    stateVars.insert(model.inputVarByKey.at(key));
  }
  const auto readsState = [&](BoolExpr* expr) {
    const auto reads = expr == nullptr ? std::set<size_t>{} : expr->getSupportVars();
    return std::any_of(reads.begin(), reads.end(),
                       [&](const auto var) { return stateVars.contains(var); });
  };
  const std::string outside = "Reads a signal that is not modelled";
  // The article with the rule for a preset (Smrcka and others, FMICS 2006,
  // section 3) assumes one set and/or reset signal for the whole design.
  std::set<BoolExpr*> resetSignals;
  for (const auto& key : model.stateBits) {
    const auto pinsIt = model.pinsByStateKey.find(key);
    if (pinsIt == model.pinsByStateKey.end()) {
      if (!model.connectivitySkipInfoByKey.contains(key)) {
        unknown.insert(model.inputVarByKey.at(key));
      }
      continue;
    }
    StatePins& pins = pinsIt->second;
    if (pins.isLatch) {
      if (pins.clear != nullptr || pins.preset != nullptr) {
        leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal,
                 "A latch with a clear or preset pin is not modelled");
      }
      continue;
    }
    dropTiedOffControls(pins);
    for (BoolExpr* control : {pins.clear, pins.preset}) {
      if (control != nullptr) {
        resetSignals.insert(control);
      }
    }
  }
  for (const auto& key : model.stateBits) {
    const auto pinsIt = model.pinsByStateKey.find(key);
    if (pinsIt == model.pinsByStateKey.end()) {
      continue;
    }
    const StatePins& pins = pinsIt->second;
    if (!pins.isLatch && pins.preset != nullptr &&
        (pins.clear != nullptr || resetSignals.size() != 1)) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal,
               pins.clear != nullptr
                   ? "A register with both an asynchronous clear and a preset is not modelled"
                   : "A register with an asynchronous preset is modelled only in a design with "
                     "one asynchronous set and reset signal");
    }
    // The rule of the articles reads a clear or preset after the step only. A
    // register that a clock edge releases from a clear made by a register on
    // the same clock then takes its data, where Verilog keeps it cleared.
    if (!pins.isLatch && (readsState(pins.clear) || readsState(pins.preset))) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal,
               "A register whose asynchronous clear or preset is made by a register is not modelled");
    }
    if (model.regionUpdateByStateKey.contains(key)) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal,
               "A register of a program or clocking block is not modelled");
    }
    const auto reads = pins.clock->getSupportVars();
    if (std::any_of(reads.begin(), reads.end(),
                    [&](const auto var) { return unknown.contains(var); })) {
      leaveOut(key, ConnectivitySkipOrigin::NoDriver,
               "Its clock reads a net without a driver or an unknown constant");
    }
    if (readsOutside(pins.clock) || readsOutside(pins.data) || readsOutside(pins.clear) ||
        readsOutside(pins.preset)) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal, outside);
    }
  }
  for (const auto& [key, expr] : model.observedOutputExprByKey) {
    if (readsOutside(expr)) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal, outside);
    }
  }

  {
    StepValues values(model);
    std::vector<std::pair<SignalKey, const char*>> left;
    for (const auto& key : model.stateBits) {
      const size_t var = model.inputVarByKey.at(key);
      if (model.connectivitySkipInfoByKey.contains(key)) {
        continue;
      }
      if (values.movedByRegister(var)) {
        left.emplace_back(key, "A register whose clock or enable is made by a register that "
                               "changes in the same step is not modelled");
      } else if (values.readsOwnClock(var)) {
        left.emplace_back(key, "A register that reads its own clock as data is not modelled");
      }
    }
    for (const auto& [key, reason] : left) {
      leaveOut(key, ConnectivitySkipOrigin::OpaqueInternal, reason);
    }
  }

  // From here on a register that is left out has only its variable, which marks
  // what reads it.
  StepValues values(model);
  const auto noValue = [&](const SignalKey& key) {
    leaveOut(key, ConnectivitySkipOrigin::LogicalLoop,
             "Its value in a step depends on itself");
  };
  std::unordered_map<SignalKey, BoolExpr*, SignalKeyHash> next;
  for (const auto& key : model.stateBits) {
    const size_t var = model.inputVarByKey.at(key);
    if (model.connectivitySkipInfoByKey.contains(key)) {
      continue;
    }
    BoolExpr* kept = values.kept(var);
    if (kept == nullptr) {
      noValue(key);
      continue;
    }
    next.emplace(key, kept);
    if (BoolExpr* shown = values.before(BoolExpr::Var(var)); shown != BoolExpr::Var(var)) {
      model.shownStateExprByStateKey.emplace(key, shown);
    }
  }
  for (auto& [key, expr] : model.observedOutputExprByKey) {
    if (BoolExpr* shown = values.before(expr)) {
      expr = shown;
    } else {
      noValue(key);
    }
  }
  for (auto& [key, expr] : next) {
    model.nextStateExprByStateKey.insert_or_assign(key, expr);
  }
}

std::vector<std::string> inputsReadAfterStep(const SequentialDesignModel& model) {
  std::unordered_set<size_t> read;
  const auto add = [&](BoolExpr* expr) {
    const auto vars = expr->getSupportVars();
    read.insert(vars.begin(), vars.end());
  };
  for (const auto& key : model.stateBits) {
    add(model.nextStateExprByStateKey.at(key));
  }
  std::vector<std::string> names;
  for (const auto& key : model.environmentInputs) {
    const auto afterIt = model.inputVarAfterStep.find(model.inputVarByKey.at(key));
    if (afterIt != model.inputVarAfterStep.end() && read.contains(afterIt->second)) {
      names.push_back(model.displayNameByKey.at(key));
    }
  }
  return names;
}

void addInputLevels(SequentialDesignModel& model, const std::vector<std::string>& names) {
  const std::unordered_set<std::string> wanted(names.begin(), names.end());
  size_t nextVar = model.nextSyntheticVarID();
  for (const auto& [_, var] : model.inputVarAfterStep) {
    nextVar = std::max(nextVar, var + 1);
  }
  // The two variables of an input change places: its own becomes the value
  // after the step.
  std::unordered_map<size_t, BoolExpr*> places;
  for (const auto& key : model.environmentInputs) {
    const std::string& name = model.displayNameByKey.at(key);
    if (!wanted.contains(name)) {
      continue;
    }
    const size_t var = model.inputVarByKey.at(key);
    const auto afterIt = model.inputVarAfterStep.find(var);
    const size_t level = afterIt == model.inputVarAfterStep.end() ? nextVar++ : afterIt->second;
    places.emplace(var, BoolExpr::Var(level));
    places.emplace(level, BoolExpr::Var(var));
    const SignalKey levelKey = SequentialDesignModel::clockLevelStateKey(key);
    model.stateBits.push_back(levelKey);
    model.inputVarByKey.emplace(levelKey, level);
    model.displayNameByKey.emplace(levelKey, name + "#level");
    model.initialStateValueByKey.emplace(levelKey, false);
    model.clockLevelInputs.push_back(key);
  }
  model.inputVarAfterStep.clear();
  if (places.size() == 0) {
    return;
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  for (auto* formulas : {&model.nextStateExprByStateKey, &model.observedOutputExprByKey,
                         &model.shownStateExprByStateKey}) {
    for (auto& [_, expr] : *formulas) {
      expr = substituteBoolExprVariableExpressions(expr, places, memo);
    }
  }
  for (const auto& key : model.clockLevelInputs) {
    model.nextStateExprByStateKey.emplace(SequentialDesignModel::clockLevelStateKey(key),
                                          BoolExpr::Var(model.inputVarByKey.at(key)));
  }
}

void startAtAnyLevel(SequentialDesignModel& model, const std::vector<SignalKey>& keys) {
  const size_t begun = model.nextSyntheticVarID();
  std::unordered_map<size_t, BoolExpr*> before;
  std::vector<std::pair<SignalKey, BoolExpr*>> levels;
  for (const auto& key : keys) {
    const SignalKey levelKey = SequentialDesignModel::clockLevelStateKey(key);
    if (const auto level = model.inputVarByKey.find(levelKey);
        level != model.inputVarByKey.end()) {
      BoolExpr* value = choose(BoolExpr::Var(begun), BoolExpr::Var(level->second),
                               BoolExpr::Var(model.inputVarByKey.at(key)));
      before.emplace(level->second, value);
      levels.emplace_back(levelKey, value);
    }
  }
  if (levels.size() == 0) {
    return;
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  for (auto* formulas : {&model.nextStateExprByStateKey, &model.observedOutputExprByKey,
                         &model.shownStateExprByStateKey}) {
    for (auto& [_, expr] : *formulas) {
      expr = substituteBoolExprVariableExpressions(expr, before, memo);
    }
  }
  model.shownStateExprByStateKey.insert(levels.begin(), levels.end());
  const SignalKey key = SequentialDesignModel::begunStateKey();
  model.stateBits.push_back(key);
  model.inputVarByKey.emplace(key, begun);
  model.displayNameByKey.emplace(key, "#begun");
  model.initialStateValueByKey.emplace(key, false);
  model.nextStateExprByStateKey.emplace(key, BoolExpr::createTrue());
}

}  // namespace KEPLER_FORMAL::SEC
