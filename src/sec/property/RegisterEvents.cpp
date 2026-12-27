// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/RegisterEvents.h"

#include <algorithm>
#include <iterator>
#include <set>
#include <utility>

#include "clocks/SecClockModel.h"
#include "property/BoolExprOps.h"

namespace KEPLER_FORMAL::SEC {

using namespace PropertyLogic;

namespace {

bool isConstant(BoolExpr* expr) {
  return expr == constTrue() || expr == constFalse();
}

bool isConstant(BoolExpr* high, BoolExpr* low) {
  return high == low && isConstant(low);
}

BoolExpr* iteExpr(BoolExpr* condition, BoolExpr* then, BoolExpr* otherwise) {
  return orExpr(andExpr(condition, then),
                andExpr(notExpr(condition), otherwise));
}

// Whether an expression is 0 whatever the signals that it reads are, tried for
// the values of up to `variables` of them.
bool isNever(BoolExpr* expr, size_t variables = 10) {
  if (isConstant(expr)) {
    return expr == constFalse();
  }
  const size_t var = *expr->getSupportVars().begin();
  const auto at = [&](BoolExpr* level) {
    return substituteBoolExprVariableExpressions(
        expr, std::unordered_map<size_t, BoolExpr*>{{var, level}});
  };
  return variables != 0 && isNever(at(constFalse()), variables - 1) &&
         isNever(at(constTrue()), variables - 1);
}

}  // namespace

RegisterEvents::RegisterEvents(const SequentialDesignModel& model,
                               const Expressions& driven,
                               const std::unordered_set<size_t>& sequence,
                               bool clockIsSignal)
    : model_(model), clockIsSignal_(clockIsSignal) {
  for (const auto& key : model_.stateBits) {
    if (const auto var = model_.inputVarByKey.find(key);
        var != model_.inputVarByKey.end()) {
      stateByVar_.emplace(var->second, &key);
      states_.push_back(var->second);
    }
  }
  if (!clockIsSignal_) {
    for (const auto& carrier : model_.clockCarrierClasses) {
      const bool rising = carrier.phase == ClockPhase::Pos;
      whileHigh_.emplace(carrier.varID, rising ? constTrue() : constFalse());
      whileLow_.emplace(carrier.varID, rising ? constFalse() : constTrue());
    }
    for (const auto* events :
         {&model_.clockEventByStateKey, &model_.memoryClockEventByKey}) {
      for (const auto& [key, event] : *events) {
        if (const auto var = model_.inputVarByKey.find(event.domain);
            var != model_.inputVarByKey.end()) {
          whileHigh_.emplace(var->second, constTrue());
          whileLow_.emplace(var->second, constFalse());
        }
      }
    }
  }
  collect(driven, sequence);
  if (events_.size() != 0 || latches_.size() != 0 || settlesNext_) {
    countRounds();
    settleStart(sequence);
  }
  spreadProblems();
}

void RegisterEvents::Reads::add(const Reads& other) {
  registers.insert(registers.end(), other.registers.begin(),
                   other.registers.end());
  inputs.insert(inputs.end(), other.inputs.begin(), other.inputs.end());
  latches.insert(latches.end(), other.latches.begin(), other.latches.end());
  clock = clock || other.clock;
  sequence = sequence || other.sequence;
  unknown = unknown || other.unknown;
}

void RegisterEvents::collect(const Expressions& driven,
                             const std::unordered_set<size_t>& sequence) {
  std::unordered_set<size_t> inputs;
  for (const auto& key : model_.environmentInputs) {
    if (const auto var = model_.inputVarByKey.find(key);
        var != model_.inputVarByKey.end()) {
      inputs.insert(var->second);
    }
  }
  // Before the design starts: the declared start values, and nothing else.
  Values before;
  for (const size_t var : inputs) {
    before.emplace(var, Value{constFalse(), constFalse()});
  }
  for (const size_t var : states_) {
    const auto start = model_.initialStateValueByKey.find(*stateByVar_.at(var));
    start_.emplace(var, start == model_.initialStateValueByKey.end()
                            ? Value{constFalse(), constFalse()}
                            : known(start->second ? constTrue() : constFalse()));
  }
  before.insert(start_.begin(), start_.end());
  Expressions inReset;
  for (const size_t var : sequence) {
    inReset.emplace(var, constFalse());
  }

  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  std::unordered_map<BoolExpr*, BoolExpr*> highMemo;
  std::unordered_map<BoolExpr*, BoolExpr*> lowMemo;
  std::unordered_map<BoolExpr*, Value> beforeMemo;
  const auto withDriven = [&](BoolExpr* expr) {
    return substituteBoolExprVariableExpressions(expr, driven, memo);
  };
  const auto form = [&](BoolExpr* expr) {
    return Formula{
        substituteBoolExprVariableExpressions(expr, whileHigh_, highMemo),
        substituteBoolExprVariableExpressions(expr, whileLow_, lowMemo)};
  };
  const auto nextOf = [&](size_t var) -> BoolExpr* {
    const auto next = model_.nextStateExprByStateKey.find(*stateByVar_.at(var));
    return next == model_.nextStateExprByStateKey.end() ? nullptr : next->second;
  };

  // The latches, and what a formula reads through them.
  const auto isLatch = [&](size_t var) {
    return model_.latchByVar.count(var) != 0 &&
           (stateByVar_.count(var) == 0 ? !clockIsSignal_
                                        : nextOf(var) != nullptr);
  };
  std::unordered_map<BoolExpr*, Reads> ownReadsMemo;
  const auto ownReadsOf = [&](BoolExpr* expr) -> const Reads& {
    if (const auto found = ownReadsMemo.find(expr);
        found != ownReadsMemo.end()) {
      return found->second;
    }
    Reads reads;
    for (const size_t var : expr->getSupportVars()) {
      if (var < 2) {
        continue;
      }
      if (whileHigh_.count(var) != 0) {
        reads.clock = true;
      } else if (isLatch(var)) {
        reads.latches.push_back(var);
      } else if (stateByVar_.count(var) != 0) {
        reads.registers.push_back(var);
      } else if (inputs.count(var) != 0) {
        reads.inputs.push_back(var);
      } else if (sequence.count(var) != 0) {
        reads.sequence = true;
      } else {
        reads.unknown = true;
      }
    }
    return ownReadsMemo.emplace(expr, std::move(reads)).first->second;
  };
  std::unordered_map<BoolExpr*, Reads> readsMemo;
  const auto readsOf = [&](BoolExpr* expr) -> const Reads& {
    if (const auto found = readsMemo.find(expr); found != readsMemo.end()) {
      return found->second;
    }
    Reads reads;
    std::unordered_set<size_t> latches;
    std::vector<BoolExpr*> pending{expr};
    while (pending.size() != 0) {
      const Reads& own = ownReadsOf(pending.back());
      pending.pop_back();
      reads.add(own);
      for (const size_t var : own.latches) {
        if (latches.insert(var).second) {
          const auto& latch = model_.latchByVar.at(var);
          pending.push_back(withDriven(latch.active));
          pending.push_back(withDriven(latch.value));
        }
      }
    }
    for (auto* vars : {&reads.registers, &reads.inputs, &reads.latches}) {
      std::sort(vars->begin(), vars->end());
      vars->erase(std::unique(vars->begin(), vars->end()), vars->end());
    }
    return readsMemo.emplace(expr, std::move(reads)).first->second;
  };
  // The registers that a signal follows at once, also through the latches that
  // are open at the same time. No clock and no input changes while the events
  // of a time step act: a latch that they close holds its value until then.
  const auto followedAtOnce = [&](BoolExpr* signal) {
    std::vector<Expressions> phases;
    if (!clockIsSignal_) {
      phases = {whileHigh_, whileLow_};
    } else {
      // The levels of the inputs that open the latches.
      std::set<size_t> levels;
      for (const size_t var : readsOf(signal).latches) {
        const auto own = ownReadsOf(withDriven(model_.latchByVar.at(var).active));
        levels.insert(own.inputs.begin(), own.inputs.end());
      }
      phases.emplace_back();
      for (const size_t var : levels) {
        if (phases.size() == 64) {
          break;
        }
        const std::vector<Expressions> before = phases;
        phases.clear();
        for (Expressions phase : before) {
          for (BoolExpr* level : {constFalse(), constTrue()}) {
            phase[var] = level;
            phases.push_back(phase);
          }
        }
      }
    }
    std::set<size_t> registers;
    for (const Expressions& phase : phases) {
      std::unordered_map<BoolExpr*, BoolExpr*> phaseMemo;
      const auto now = [&](BoolExpr* expr) {
        return substituteBoolExprVariableExpressions(withDriven(expr), phase,
                                                     phaseMemo);
      };
      std::unordered_set<size_t> latches;
      std::vector<BoolExpr*> pending{now(signal)};
      while (pending.size() != 0) {
        const Reads own = ownReadsOf(pending.back());
        pending.pop_back();
        registers.insert(own.registers.begin(), own.registers.end());
        for (const size_t var : own.latches) {
          const auto& latch = model_.latchByVar.at(var);
          if (BoolExpr* open = now(latch.active);
              open != constFalse() && latches.insert(var).second) {
            pending.push_back(open);
            pending.push_back(now(latch.value));
          }
        }
      }
    }
    return std::vector<size_t>(registers.begin(), registers.end());
  };
  // Latches in a ring have a value of their own as long as one of any two
  // neighbours is closed: it then holds, and the other one follows it (Paykin,
  // Huffman, Zimmerman and Beerel, arXiv 2004.10655, 2020, section III.B).
  const auto neverTogether = [&](const Formula& one, const Formula& other) {
    return isNever(andExpr(one.low, other.low)) &&
           isNever(andExpr(one.high, other.high));
  };
  const std::function<void(size_t)> placeLatch = [&](size_t var) {
    if (!isPlaced_.emplace(var, false).second) {
      return;
    }
    const auto& latch = model_.latchByVar.at(var);
    BoolExpr* active = withDriven(latch.active);
    BoolExpr* value = withDriven(latch.value);
    if (value->getSupportVars().count(var) != 0) {
      // A latch with a branch that assigns nothing holds there: its value
      // names the latch, and is the same for either value of it while the
      // latch is open. It does not read itself then (IEEE 1800-2017,
      // 9.2.2.3).
      const auto with = [&](BoolExpr* level) {
        return substituteBoolExprVariableExpressions(
            value, std::unordered_map<size_t, BoolExpr*>{{var, level}});
      };
      if (isNever(andExpr(active,
                          xorExpr(with(constFalse()), with(constTrue()))))) {
        value = with(constFalse());
      }
    }
    Reads reads = readsOf(active);
    reads.add(readsOf(value));
    const Formula open = form(active);
    bool readsLater = false;
    for (BoolExpr* expr : {active, value}) {
      for (const size_t read : expr->getSupportVars()) {
        if (!isLatch(read)) {
          continue;
        }
        placeLatch(read);
        if (isPlaced_.at(read)) {
          continue;
        }
        readsLater = true;
        if (!neverTogether(
                open, form(withDriven(model_.latchByVar.at(read).active)))) {
          problems_.emplace(var, "a latch that reads itself");
        }
      }
    }
    if (reads.unknown) {
      problems_.emplace(var, "a latch that reads what the model leaves out");
    }
    if (stateByVar_.count(var) == 0 && open.low != constTrue()) {
      problems_.emplace(var,
                        "a latch open while the clock is high that registers "
                        "on the falling edge read");
    }
    const auto key = stateByVar_.find(var);
    latches_.push_back({var, open, form(value), std::move(reads.registers),
                        key != stateByVar_.end() &&
                            model_.regionUpdateByStateKey.count(*key->second),
                        readsLater});
    isPlaced_[var] = true;
  };
  const auto placeLatchesOf = [&](BoolExpr* expr) {
    for (const size_t read : expr->getSupportVars()) {
      if (isLatch(read)) {
        placeLatch(read);
      }
    }
  };

  // By signal: the clears, those that are active before the start, and the
  // clocks.
  std::unordered_map<BoolExpr*, size_t> eventOf[3];
  const auto addTo = [&](size_t var, BoolExpr* signal, size_t kind) {
    const auto [entry, isNew] = eventOf[kind].emplace(signal, events_.size());
    if (isNew) {
      placeLatchesOf(signal);
      const Reads& reads = readsOf(signal);
      Event event;
      event.signal = form(signal);
      event.isClock = kind == 2;
      event.activeBefore = kind == 1;
      event.reads = reads.latches.size() == 0 ? reads.registers
                                          : followedAtOnce(signal);
      event.inputs = reads.inputs;
      event.latches = reads.latches;
      event.readsClock = reads.clock;
      // The end of the reset window makes no clear active that is active all
      // through it.
      event.followsInput =
          reads.inputs.size() != 0 ||
          (reads.sequence &&
           (event.isClock || substituteBoolExprVariableExpressions(
                                 signal, inReset) != constTrue()));
      if (event.isClock && isConstant(event.signal.low)) {
        event.followsInput = false;
      }
      events_.push_back(std::move(event));
    }
    events_[entry->second].registers.push_back(var);
    return entry->second;
  };

  // The registers that change after those of the design.
  for (const size_t var : states_) {
    const auto found = model_.regionUpdateByStateKey.find(*stateByVar_.at(var));
    if (found == model_.regionUpdateByStateKey.end() ||
        found->second.data == nullptr) {
      continue;
    }
    const RegionUpdate& update = found->second;
    Register& reg = registers_[var];
    using Region = naja::NL::NLDB0::UpdateRegion;
    reg.part = update.region == Region::Sample          ? Part::Sample
               : update.region == Region::ClockingEvent ? Part::ClockingEvent
                                                        : Part::Checker;
    reg.followed = true;
    const auto read = [&](BoolExpr* expr) {
      expr = withDriven(expr);
      if (readsOf(expr).unknown) {
        problems_.emplace(var,
                          "a register of a checker or a clocking block that "
                          "reads what the model leaves out");
      }
      return form(expr);
    };
    reg.gate = read(update.gate);
    reg.condition = read(update.condition);
    reg.data = read(update.data);
  }

  for (const size_t var : states_) {
    const auto clear = model_.asyncControlByStateKey.find(*stateByVar_.at(var));
    if (clear == model_.asyncControlByStateKey.end() || isLatch(var)) {
      continue;
    }
    BoolExpr* active = withDriven(clear->second.active);
    BoolExpr* value = withDriven(clear->second.value);
    if (readsOf(active).unknown) {
      // The clear makes no difference to a register with one value only.
      if (nextOf(var) != value) {
        problems_.emplace(
            var, "a register whose asynchronous clear reads what the model "
                 "leaves out");
      }
    } else if (active != constFalse()) {
      Register& reg = registers_[var];
      reg.value = form(value);
      reg.clear = addTo(
          var, active,
          evaluate(clear->second.active, before, beforeMemo).one == constTrue());
      if (reg.part == Part::Checker) {
        events_[*reg.clear].ofChecker = true;
        if (!isConstant(value)) {
          problems_.emplace(var,
                            "a register of a checker with an asynchronous load");
        }
      }
      if (!isConstant(value)) {
        reg.followed = true;
        placeLatchesOf(value);
        for (const size_t read : readsOf(value).registers) {
          // A cell that keeps its own value while both are active.
          if (read != var) {
            events_[*reg.clear].reads.push_back(read);
          }
        }
      }
    }
  }

  // With one clock: what may change while the clock is high, before its
  // falling edge, and while it is low.
  std::unordered_set<size_t> changesWhileHigh;
  std::unordered_set<size_t> changesWhileLow;
  for (const size_t var : states_) {
    if (clockIsSignal_ || isLatch(var)) {
      continue;
    }
    BoolExpr* next = nextOf(var);
    const bool moves = next != nullptr && next != BoolExpr::Var(var);
    const bool falling = changesAtFallingEdge(var);
    const bool gated =
        model_.gatedClockByStateKey.count(*stateByVar_.at(var)) != 0;
    const auto reg = registers_.find(var);
    const bool cleared = reg != registers_.end() && reg->second.clear;
    if ((moves && (falling || gated)) || cleared) {
      changesWhileLow.insert(var);
    }
    if ((moves && (!falling || gated)) ||
        (cleared &&
         (events_[*reg->second.clear].readsClock ||
          events_[*reg->second.clear].reads.size() != 0))) {
      changesWhileHigh.insert(var);
    }
  }
  // The latches that change while the clock is high, and while it is low: open
  // then, with something that they read and that changes.
  std::unordered_set<size_t> latchChanges[2];
  const auto changes = [&](BoolExpr* expr, Clock clock) {
    const auto support = expr->getSupportVars();
    return std::any_of(support.begin(), support.end(), [&](size_t var) {
      if (var < 2) {
        return false;
      }
      if (isLatch(var)) {
        return latchChanges[clock == Clock::High ? 0 : 1].count(var) != 0;
      }
      return clock == Clock::High
                 ? changesWhileHigh.count(var) != 0
                 : changesWhileLow.count(var) != 0 || inputs.count(var) != 0 ||
                       sequence.count(var) != 0;
    });
  };
  const auto readsClockItself = [&](BoolExpr* expr) {
    const auto support = expr->getSupportVars();
    return std::any_of(support.begin(), support.end(), [&](size_t var) {
      return whileHigh_.count(var) != 0;
    });
  };
  for (const Clock clock : {Clock::High, Clock::Low}) {
    auto& changing = latchChanges[clock == Clock::High ? 0 : 1];
    std::vector<size_t> pending;
    std::unordered_map<size_t, std::vector<size_t>> readers;
    for (const auto& [var, latch] : model_.latchByVar) {
      BoolExpr* open = form(withDriven(latch.active)).at(clock);
      if (clockIsSignal_ || !isLatch(var) || open == constFalse()) {
        continue;
      }
      BoolExpr* value = form(withDriven(latch.value)).at(clock);
      if (readsClockItself(latch.active) || readsClockItself(latch.value) ||
          changes(open, clock) || changes(value, clock)) {
        pending.push_back(var);
      }
      for (BoolExpr* expr : {open, value}) {
        for (const size_t read : expr->getSupportVars()) {
          if (isLatch(read)) {
            readers[read].push_back(var);
          }
        }
      }
    }
    while (pending.size() != 0) {
      const size_t var = pending.back();
      pending.pop_back();
      if (changing.insert(var).second) {
        const auto& more = readers[var];
        pending.insert(pending.end(), more.begin(), more.end());
      }
    }
  }
  // Whether a signal changes with a latch that is open, at a level of the
  // clock. A gate that gives the same value for either value of the latch
  // whenever that latch is open passes no change of it on, as the second of
  // two clock gates in a row: no race (IEEE 1800-2017, 9.2.2.3 and 4.7).
  const auto readsOpenLatch = [&](BoolExpr* expr, Clock clock) {
    const auto support = expr->getSupportVars();
    return std::any_of(support.begin(), support.end(), [&](size_t var) {
      if (latchChanges[clock == Clock::High ? 0 : 1].count(var) == 0) {
        return false;
      }
      const auto with = [&](BoolExpr* level) {
        return substituteBoolExprVariableExpressions(
            expr, std::unordered_map<size_t, BoolExpr*>{{var, level}});
      };
      BoolExpr* open =
          form(withDriven(model_.latchByVar.at(var).active)).at(clock);
      return !isNever(
          andExpr(open, xorExpr(with(constFalse()), with(constTrue()))));
    });
  };

  // With the clocks as signals: whether a signal passes an input on while a
  // latch that this input opens is open, so that both change it at once and in
  // no order (IEEE 1800-2017, 4.7).
  const auto racesWithLatch = [&](BoolExpr* signal) {
    const auto latches = readsOf(signal).latches;
    for (const size_t input : signal->getSupportVars()) {
      if (latches.size() == 0 || inputs.count(input) == 0) {
        continue;
      }
      for (BoolExpr* level : {constFalse(), constTrue()}) {
        const Expressions at{{input, level}};
        BoolExpr* passed = substituteBoolExprVariableExpressions(signal, at);
        const auto reads = readsOf(passed).latches;
        for (const size_t var : reads) {
          const auto& latch = model_.latchByVar.at(var);
          const auto readsInput = [&](BoolExpr* expr) {
            return expr->getSupportVars().count(input) != 0;
          };
          // The signal is the same for either value of a latch that it reads
          // directly whenever that latch is open: no change of it gets
          // through, as in the second of two clock gates in a row.
          const auto with = [&](BoolExpr* value) {
            return substituteBoolExprVariableExpressions(
                passed, std::unordered_map<size_t, BoolExpr*>{{var, value}});
          };
          BoolExpr* open =
              substituteBoolExprVariableExpressions(latch.active, at);
          if ((readsInput(latch.active) || readsInput(latch.value)) &&
              open != constFalse() &&
              (passed->getSupportVars().count(var) == 0 ||
               !isNever(andExpr(
                   open, xorExpr(with(constFalse()), with(constTrue())))))) {
            return true;
          }
        }
      }
    }
    return false;
  };

  // By clock pin with a gate: whether the gate can open away from the edges of
  // the clock input, and whether it then reads a latch that is open.
  std::unordered_map<BoolExpr*, std::pair<bool, bool>> gateMemo;
  for (const size_t var : states_) {
    const auto& key = *stateByVar_.at(var);
    BoolExpr* pin = nullptr;
    BoolExpr* data = nullptr;
    if (const auto gated = model_.gatedClockByStateKey.find(key);
        gated != model_.gatedClockByStateKey.end()) {
      pin = withDriven(gated->second.pin);
      data = gated->second.data;
    } else if (const auto clock = model_.clockExprByStateKey.find(key);
               clockIsSignal_ && clock != model_.clockExprByStateKey.end() &&
               (clock->second->getOp() != Op::VAR ||
                inputs.count(clock->second->getId()) == 0)) {
      pin = withDriven(clock->second);
      data = nextOf(var);
    }
    if (pin == nullptr || data == nullptr) {
      continue;
    }
    if (!clockIsSignal_) {
      const auto [gate, isNew] = gateMemo.try_emplace(pin, false, false);
      if (isNew) {
        const Formula levels = form(pin);
        gate->second = {changes(levels.high, Clock::High) ||
                            changes(levels.low, Clock::Low),
                        readsOpenLatch(levels.high, Clock::High) ||
                            readsOpenLatch(levels.low, Clock::Low)};
      }
      if (!gate->second.first) {
        continue;
      }
      if (gate->second.second) {
        problems_.emplace(var,
                          "a register on a clock gated by a latch that is open "
                          "while the gate passes the clock");
        continue;
      }
    }
    if (clockIsSignal_ && racesWithLatch(pin)) {
      problems_.emplace(var,
                        "a register on a clock gated by a latch that is open "
                        "while the gate passes the clock");
      continue;
    }
    data = withDriven(data);
    if (readsOf(pin).unknown || readsOf(data).unknown) {
      problems_.emplace(
          var, "a register whose clock reads what the model leaves out");
      continue;
    }
    Register& reg = registers_[var];
    reg.clock = addTo(var, pin, 2);
    reg.followed = true;
    hasClocks_ = true;
    // The change of an input that makes the edge has happened when the block
    // runs (IEEE 1800-2017, 4.6 and 9.4.2). One that changes for itself in the
    // same step is read as it was.
    Event& event = events_[*reg.clock];
    const std::vector<size_t> read =
        readsOf(reg.part == Part::Design
                    ? data
                    : withDriven(model_.regionUpdateByStateKey.at(key).condition))
            .inputs;
    std::vector<size_t> others;
    std::set_difference(read.begin(), read.end(), event.inputs.begin(),
                        event.inputs.end(), std::back_inserter(others));
    if (others.size() != read.size()) {
      reg.readsInputOfClock = true;
      event.otherInputs.insert(event.otherInputs.end(), others.begin(),
                               others.end());
    }
    if (reg.part == Part::Design) {
      reg.data = form(data);
      reg.reads = readsOf(data).registers;
      placeLatchesOf(data);
    } else if (reg.part == Part::Checker) {
      events_[*reg.clock].ofChecker = true;
      if (model_.regionUpdateByStateKey.at(key).region ==
          naja::NL::NLDB0::UpdateRegion::ConditionalChecker) {
        problems_.emplace(var,
                          "a block of a checker with `iff` in its event "
                          "control, on a clock that the design makes");
      }
    }
  }

  // The cells of a memory that several clocks write.
  for (const size_t var : states_) {
    const auto found = model_.writesByMemoryCell.find(*stateByVar_.at(var));
    if (!clockIsSignal_ || found == model_.writesByMemoryCell.end()) {
      continue;
    }
    Register& reg = registers_[var];
    reg.followed = true;
    for (const ClockedWrite& port : found->second) {
      Write write;
      BoolExpr* const pin = withDriven(port.pin);
      BoolExpr* const condition = withDriven(port.condition);
      BoolExpr* const data = withDriven(port.data);
      Reads read = readsOf(condition);
      read.add(readsOf(data));
      if (read.unknown || readsOf(pin).unknown) {
        problems_.emplace(var,
                          "a memory cell whose write reads what the model "
                          "leaves out");
        break;
      }
      write.condition = form(condition);
      write.data = form(data);
      if (port.event) {
        write.input = model_.inputVarByKey.at(port.event->domain);
        write.rising = port.event->phase == ClockPhase::Pos;
      } else if (racesWithLatch(pin)) {
        problems_.emplace(var,
                          "a register on a clock gated by a latch that is open "
                          "while the gate passes the clock");
        break;
      } else {
        write.clock = addTo(var, pin, 2);
        hasClocks_ = true;
        reg.reads.insert(reg.reads.end(), read.registers.begin(),
                         read.registers.end());
        placeLatchesOf(condition);
        placeLatchesOf(data);
        // Of new inputs that make the edge it reads those of the clock as they
        // are now, and the others as they were.
        Event& event = events_[*write.clock];
        std::sort(read.inputs.begin(), read.inputs.end());
        std::set_difference(read.inputs.begin(), read.inputs.end(),
                            event.inputs.begin(), event.inputs.end(),
                            std::back_inserter(event.otherInputs));
      }
      reg.writes.push_back(std::move(write));
    }
  }

  // The next value of a latch in the model is what it shows at the end of a
  // step. That is not all of it when the enable changes in between: while the
  // clock is high, for a latch that the clock opens, or while it is low after
  // what the latch reads has changed.
  for (const size_t var : states_) {
    if (!isLatch(var)) {
      continue;
    }
    if (clockIsSignal_) {
      placeLatch(var);
      continue;
    }
    const auto& latch = model_.latchByVar.at(var);
    const Formula open = form(withDriven(latch.active));
    if (readsClockItself(latch.active) && changes(open.high, Clock::High)) {
      placeLatch(var);
      continue;
    }
    if (!changes(open.low, Clock::Low)) {
      continue;
    }
    Reads reads = readsOf(withDriven(latch.active));
    reads.add(readsOf(withDriven(latch.value)));
    if (readsClockItself(latch.value) ||
        std::any_of(reads.registers.begin(), reads.registers.end(),
                    [&](size_t read) {
                      return changesWhileHigh.count(read) != 0 ||
                             changesWhileLow.count(read) != 0;
                    })) {
      placeLatch(var);
    }
  }

  if (!needsParts()) {
    // They change with the registers of the design, and nothing sees them
    // before the next edge.
    std::erase_if(registers_, [](const auto& entry) {
      return entry.second.part != Part::Design && !entry.second.clear;
    });
    for (auto& [_, reg] : registers_) {
      reg.part = Part::Design;
    }
    for (Event& event : events_) {
      event.ofChecker = false;
    }
    return;
  }
  settlesNext_ = true;
  for (const size_t var : states_) {
    const auto reg = registers_.find(var);
    if (reg == registers_.end() || reg->second.part == Part::Design) {
      continue;
    }
    const auto& update = model_.regionUpdateByStateKey.at(*stateByVar_.at(var));
    for (BoolExpr* expr : {update.gate, update.condition, update.data}) {
      placeLatchesOf(withDriven(expr));
    }
    // It finds the clears of the time step done.
    for (const size_t read : readsOf(withDriven(update.data)).registers) {
      if (const auto found = registers_.find(read);
          reg->second.part == Part::ClockingEvent &&
          found != registers_.end()) {
        found->second.followed = true;
      }
    }
  }
}

// The parts of a time step matter for a block that waits for a clocking block,
// for a clock that comes later than the edge of the clock input, for a latch
// that the events follow, for a clear that follows a register, for an event
// that a clocking block or a checker makes, for a register on such a clock
// that loads a register of a later part, and for a sampled clock.
bool RegisterEvents::needsParts() const {
  const auto later = [&](size_t var) {
    const auto reg = registers_.find(var);
    return reg != registers_.end() && reg->second.part != Part::Design;
  };
  if (std::none_of(states_.begin(), states_.end(), later)) {
    return std::any_of(latches_.begin(), latches_.end(),
                       [](const Latch& latch) { return latch.ofChecker; });
  }
  const auto differs = [](const Formula& formula) {
    return formula.high != formula.low;
  };
  return latches_.size() != 0 ||
         std::any_of(events_.begin(), events_.end(),
                     [&](const Event& event) {
                       return std::any_of(event.reads.begin(),
                                          event.reads.end(), later) ||
                              ((event.isClock || event.readsClock ||
                                event.reads.size() != 0) &&
                               std::any_of(event.registers.begin(),
                                           event.registers.end(), later));
                     }) ||
         std::any_of(registers_.begin(), registers_.end(),
                     [&](const auto& entry) {
                       const Register& reg = entry.second;
                       // What an edge that is an event loads is read when
                       // that edge comes, before the later parts change.
                       return reg.part == Part::ClockingEvent ||
                              std::any_of(reg.reads.begin(), reg.reads.end(),
                                          later) ||
                              (reg.part != Part::Design &&
                               (differs(reg.gate) || differs(reg.condition) ||
                                differs(reg.data)));
                     });
}

std::vector<size_t> RegisterEvents::eventsOf(const Register& reg) {
  std::vector<size_t> events;
  for (const auto& event : {reg.clear, reg.clock}) {
    if (event) {
      events.push_back(*event);
    }
  }
  for (const Write& write : reg.writes) {
    if (write.clock) {
      events.push_back(*write.clock);
    }
  }
  return events;
}

// The events in the order they read one another's registers. One that reads
// no register has its last value at once, and one that reads others a round
// after them. Events that read one another's registers in a circle have no
// such order: clears and clocks that do are left out.
void RegisterEvents::countRounds() {
  std::vector<std::vector<size_t>> after(events_.size());
  for (size_t i = 0; i < events_.size(); ++i) {
    for (const size_t read : events_[i].reads) {
      if (const auto reg = registers_.find(read); reg != registers_.end()) {
        reg->second.followed = true;
        for (const auto& event : eventsOf(reg->second)) {
          after[i].push_back(event);
        }
      }
    }
  }
  for (const Latch& latch : latches_) {
    for (const size_t read : latch.reads) {
      if (const auto reg = registers_.find(read); reg != registers_.end()) {
        reg->second.followed = true;
      }
    }
  }
  // An edge that comes later in the time step finds the clears done that came
  // before it.
  std::vector<size_t> loaded;
  for (const auto& [_, reg] : registers_) {
    loaded.insert(loaded.end(), reg.reads.begin(), reg.reads.end());
  }
  for (const size_t read : loaded) {
    if (const auto reg = registers_.find(read); reg != registers_.end()) {
      reg->second.followed = true;
    }
  }
  std::vector<size_t> index(events_.size(), 0);
  std::vector<size_t> low(events_.size(), 0);
  std::vector<bool> open(events_.size(), false);
  std::vector<size_t> stack;
  size_t next = 0;
  const std::function<void(size_t)> visit = [&](size_t at) {
    index[at] = low[at] = ++next;
    stack.push_back(at);
    open[at] = true;
    for (const size_t read : after[at]) {
      if (index[read] == 0) {
        visit(read);
        low[at] = std::min(low[at], low[read]);
      } else if (open[read]) {
        low[at] = std::min(low[at], index[read]);
      }
    }
    if (low[at] != index[at]) {
      return;
    }
    const std::vector<size_t> group(
        std::find(stack.begin(), stack.end(), at), stack.end());
    stack.resize(stack.size() - group.size());
    size_t before = 0;
    bool loop = false;
    bool clock = false;
    bool constant = true;
    bool followsInput = false;
    for (const size_t member : group) {
      clock = clock || events_[member].isClock;
      followsInput = followsInput || events_[member].followsInput;
      for (const size_t read : after[member]) {
        if (std::find(group.begin(), group.end(), read) != group.end()) {
          loop = true;
        } else {
          before = std::max(before, events_[read].rounds);
          followsInput = followsInput || events_[read].followsInput;
        }
      }
      for (const size_t var : events_[member].registers) {
        const auto& reg = registers_.at(var);
        constant = constant && (events_[member].isClock ||
                                isConstant(reg.value.high, reg.value.low));
      }
    }
    for (const size_t member : group) {
      open[member] = false;
      // A clear that reads its own register acts once: the register has the
      // value of the clear from then on. So does a clock: with its registers
      // changed it stays 1 or falls, and neither is an edge for them. One more
      // round gives it that level.
      events_[member].rounds = before + (loop && clock ? 2 : 1);
      events_[member].followsInput = followsInput;
      if (loop && (!constant || group.size() > 1)) {
        for (const size_t var : events_[member].registers) {
          problems_.emplace(
              var, clock ? "clocks or asynchronous clears that read one "
                           "another's registers"
                   : group.size() > 1
                       ? "asynchronous clears that read one another's registers"
                       : "a register whose asynchronous clear and preset read "
                         "the register itself");
        }
      }
    }
  };
  for (size_t i = 0; i < events_.size(); ++i) {
    if (index[i] == 0) {
      visit(i);
    }
  }
  settlesNext_ = settlesNext_ || hasClocks_ || latches_.size() != 0;
  for (const Event& event : events_) {
    if (event.ofChecker) {
      checkerTurns_ = std::max(checkerTurns_, event.rounds);
    }
    readsState_ = readsState_ || event.reads.size() != 0;
    readsClock_ = readsClock_ || event.readsClock;
    settlesNext_ = settlesNext_ ||
                   ((event.reads.size() != 0 || event.readsClock) &&
                    event.followsInput);
  }
  // One turn for the clock edge, and one for each event after it.
  ++checkerTurns_;
  hasCheckers_ =
      std::any_of(latches_.begin(), latches_.end(),
                  [](const Latch& latch) { return latch.ofChecker; }) ||
      std::any_of(registers_.begin(), registers_.end(), [](const auto& entry) {
        return entry.second.part == Part::Checker && entry.second.clear;
      });
  stepEvents_.assign(events_.size(), !settlesNext_);
  for (size_t i = 0; settlesNext_ && i < events_.size(); ++i) {
    if (!events_[i].followsInput) {
      continue;
    }
    stepEvents_[i] = true;
    // A clock edge finds the clear of its registers as it is.
    for (const size_t var : events_[i].registers) {
      if (const auto& clear = registers_.at(var).clear;
          events_[i].isClock && clear) {
        stepEvents_[*clear] = true;
      }
    }
  }
}

// In the first step an input that makes a clear active takes the signal from
// x to 1, which is an edge (IEEE 1800-2017, 9.4.2, table 9-2). A register
// without a start value is x, so a clear that depends on it has none. The
// start values of the registers are there before any block runs (6.8 and
// 10.5): a clear that is active from them alone has no edge either, and its
// register keeps the value of its declaration until its block runs.
void RegisterEvents::settleStart(const std::unordered_set<size_t>& sequence) {
  Values first = start_;
  for (const size_t var : sequence) {
    first.emplace(var, known(constFalse()));
  }
  std::vector<bool> active(events_.size());
  for (size_t i = 0; i < events_.size(); ++i) {
    active[i] = !events_[i].isClock && !events_[i].activeBefore;
  }
  const Settled settled =
      settle(first, Clock::Low, active,
             std::vector<BoolExpr*>(events_.size(), constFalse()), nullptr);
  std::unordered_map<BoolExpr*, Value> before;
  std::unordered_map<BoolExpr*, Value> after;
  for (size_t i = 0; i < events_.size(); ++i) {
    events_[i].activeAtStart = settled.active[i];
  }
  for (const auto& [var, reg] : registers_) {
    if (reg.part == Part::Checker && reg.clear) {
      BoolExpr* now =
          evaluate(events_[*reg.clear].signal.low, settled.values, after).one;
      BoolExpr* active = events_[*reg.clear].activeAtStart;
      if (active != now && !isNever(andExpr(active, notExpr(now)))) {
        problems_.emplace(var,
                          "a register of a checker whose asynchronous clear "
                          "ends in the time step in which it begins");
      }
    }
    const Value declared = start_.at(var);
    if (declared.one == declared.zero) {
      continue;
    }
    const Value value = settled.values.at(var);
    // With one clock the first step ends with the first clock edge, where
    // the block runs and finds the clear. Until then the register keeps the
    // value of its declaration.
    if (reg.clear &&
        ((clockIsSignal_ && events_[*reg.clear].activeBefore &&
          declared.one != reg.value.low) ||
         value.zero != notExpr(value.one))) {
      problems_.emplace(var,
                        "a register with a start value and an asynchronous "
                        "clear that is active at the start without an edge");
    }
    for (const size_t event : eventsOf(reg)) {
      if (!events_[event].isClock) {
        continue;
      }
      BoolExpr* signal = events_[event].signal.low;
      BoolExpr* low = evaluate(signal, first, before).one;
      BoolExpr* high = evaluate(signal, settled.values, after).one;
      if (low != high && !isNever(andExpr(high, notExpr(low)))) {
        problems_.emplace(var,
                          "a register with a start value whose clock has an "
                          "edge at the start, from an asynchronous clear");
      }
    }
  }
  start_ = settled.values;
}

// A value that reads an unknown one is not known either.
void RegisterEvents::spreadProblems() {
  if (problems_.size() == 0) {
    return;
  }
  std::unordered_map<size_t, std::vector<size_t>> readers;
  const auto read = [&](size_t reader, BoolExpr* expr) {
    if (expr != nullptr) {
      for (const size_t var : expr->getSupportVars()) {
        readers[var].push_back(reader);
      }
    }
  };
  const auto readLevels = [&](size_t reader, const Formula& formula) {
    read(reader, formula.low);
    if (formula.high != formula.low) {
      read(reader, formula.high);
    }
  };
  for (const size_t var : states_) {
    if (const auto next =
            model_.nextStateExprByStateKey.find(*stateByVar_.at(var));
        next != model_.nextStateExprByStateKey.end()) {
      read(var, next->second);
    }
    if (const auto reg = registers_.find(var); reg != registers_.end()) {
      for (const size_t event : eventsOf(reg->second)) {
        readLevels(var, events_[event].signal);
      }
      for (const auto& formula : {reg->second.value, reg->second.data,
                                  reg->second.gate, reg->second.condition}) {
        readLevels(var, formula);
      }
    }
  }
  for (const Latch& latch : latches_) {
    readLevels(latch.var, latch.open);
    readLevels(latch.var, latch.data);
  }
  std::vector<size_t> pending;
  for (const auto& [var, reason] : problems_) {
    pending.push_back(var);
  }
  std::sort(pending.begin(), pending.end());
  while (pending.size() != 0) {
    const size_t var = pending.back();
    pending.pop_back();
    for (const size_t reader : readers[var]) {
      if (problems_.emplace(reader, problems_.at(var)).second) {
        pending.push_back(reader);
      }
    }
  }
}

std::optional<std::string> RegisterEvents::problem(
    const std::vector<BoolExpr*>& roots) const {
  if (problems_.size() == 0) {
    return std::nullopt;
  }
  for (const BoolExpr* root : roots) {
    for (const size_t var : root->getSupportVars()) {
      if (const auto found = problems_.find(var); found != problems_.end()) {
        return found->second;
      }
    }
  }
  return std::nullopt;
}

bool RegisterEvents::followsClockLevel(const BoolExpr* root) const {
  if (clockIsSignal_ || !readsClock_) {
    return false;
  }
  if (root == nullptr) {
    return true;
  }
  const auto read = root->getSupportVars();
  std::vector<size_t> pending(read.begin(), read.end());
  std::unordered_set<size_t> seen;
  while (pending.size() != 0) {
    const size_t var = pending.back();
    pending.pop_back();
    const auto reg = registers_.find(var);
    if (!seen.insert(var).second || reg == registers_.end()) {
      continue;
    }
    for (const size_t event : eventsOf(reg->second)) {
      if (events_[event].readsClock) {
        return true;
      }
      pending.insert(pending.end(), events_[event].reads.begin(),
                     events_[event].reads.end());
    }
  }
  return false;
}

RegisterEvents::Value RegisterEvents::known(BoolExpr* expr) {
  return {expr, notExpr(expr)};
}

RegisterEvents::Value RegisterEvents::choose(
    BoolExpr* condition, const Value& then, const Value& otherwise) {
  if (then.zero == notExpr(then.one) &&
      otherwise.zero == notExpr(otherwise.one)) {
    return known(iteExpr(condition, then.one, otherwise.one));
  }
  return {iteExpr(condition, then.one, otherwise.one),
          iteExpr(condition, then.zero, otherwise.zero)};
}

RegisterEvents::Value RegisterEvents::evaluate(
    BoolExpr* root, const Values& values,
    std::unordered_map<BoolExpr*, Value>& memo) {
  std::vector<BoolExpr*> pending{root};
  while (pending.size() != 0) {
    BoolExpr* expr = pending.back();
    if (memo.count(expr) != 0) {
      pending.pop_back();
      continue;
    }
    if (expr->getOp() == Op::VAR) {
      const auto found = values.find(expr->getId());
      memo.emplace(expr, found == values.end() ? known(expr) : found->second);
      continue;
    }
    BoolExpr* right = expr->getRight() == nullptr ? expr->getLeft()
                                                  : expr->getRight();
    const auto a = memo.find(expr->getLeft());
    const auto b = memo.find(right);
    if (a == memo.end() || b == memo.end()) {
      pending.push_back(expr->getLeft());
      pending.push_back(right);
      continue;
    }
    const Value left = a->second;
    const Value other = b->second;
    const bool bothKnown = left.zero == notExpr(left.one) &&
                           other.zero == notExpr(other.one);
    Value value;
    switch (expr->getOp()) {
      case Op::NOT:
        value = {left.zero, left.one};
        break;
      case Op::AND:
        value = bothKnown ? known(andExpr(left.one, other.one))
                          : Value{andExpr(left.one, other.one),
                                  orExpr(left.zero, other.zero)};
        break;
      case Op::OR:
        value = bothKnown ? known(orExpr(left.one, other.one))
                          : Value{orExpr(left.one, other.one),
                                  andExpr(left.zero, other.zero)};
        break;
      default:
        value = bothKnown
                    ? known(xorExpr(left.one, other.one))
                    : Value{orExpr(andExpr(left.one, other.zero),
                                   andExpr(left.zero, other.one)),
                            orExpr(andExpr(left.one, other.one),
                                   andExpr(left.zero, other.zero))};
        break;
    }
    memo.emplace(expr, value);
  }
  return memo.at(root);
}

RegisterEvents::Value RegisterEvents::valueIn(const Values& values,
                                              size_t var) {
  const auto found = values.find(var);
  return found == values.end() ? known(BoolExpr::Var(var)) : found->second;
}

void RegisterEvents::followLatches(
    Clock clock, bool checkers, Values& values,
    std::unordered_map<BoolExpr*, Value>& memo) const {
  for (const Latch& latch : latches_) {
    const Value held = valueIn(values, latch.var);
    if (latch.ofChecker && !checkers) {
      values[latch.var] = held;
      continue;
    }
    // One that reads a later latch reads what that one holds: nothing that is
    // to be kept in `memo`.
    std::unordered_map<BoolExpr*, Value> own;
    auto& read = latch.readsLater ? own : memo;
    values[latch.var] =
        choose(evaluate(latch.open.at(clock), values, read).one,
               evaluate(latch.data.at(clock), values, read), held);
  }
}

// A clock that is gated by logic alone rises with the clock input, which the
// model follows itself: the level before is the one that comes with the clock
// input. The clear of a checker has its edge there like any other.
std::vector<BoolExpr*> RegisterEvents::levelsAt(Clock clock,
                                                const Before& before) const {
  std::vector<BoolExpr*> levels(events_.size(), constFalse());
  std::unordered_map<BoolExpr*, Value> memo;
  for (size_t i = 0; i < events_.size(); ++i) {
    const Event& event = events_[i];
    if (event.isClock || event.ofChecker) {
      levels[i] = evaluate(event.signal.at(event.isClock ? clock
                                                         : before.clock),
                           before.values, memo)
                      .one;
    }
  }
  return levels;
}

RegisterEvents::Edges RegisterEvents::edgesOfClock(
    bool falling, const Before& before) const {
  Edges edges;
  std::unordered_map<BoolExpr*, Value> memo;
  for (const size_t var : states_) {
    if (!changesLater(var) || changesAtFallingEdge(var) != falling) {
      continue;
    }
    const Register& reg = registers_.at(var);
    const auto now = [&](const Formula& formula) {
      return evaluate(formula.at(before.clock), before.values, memo).one;
    };
    if (BoolExpr* edge = andExpr(now(reg.gate), now(reg.condition));
        edge != constFalse()) {
      edges.emplace(var, edge);
    }
  }
  return edges;
}

// One time step, from the values that a clock edge or new inputs give, to the
// values that stay.
class RegisterEvents::TimeStep {
 public:
  TimeStep(const RegisterEvents& all, Clock clock,
           const std::vector<bool>& active, const Before* before, Edges edges,
           Settled& result)
      : all_(all),
        clock_(clock),
        active_(active),
        before_(before),
        edges_(std::move(edges)),
        result_(result),
        level_(all.events_.size(), constFalse()),
        rise_(all.events_.size(), constFalse()) {}

  void run() {
    do {
      for (size_t round = 0; runRound(round); ++round) {
      }
    } while (runNextPart());
  }

 private:
  using Memo = std::unordered_map<BoolExpr*, Value>;

  // The events of the design, on the values that the round before has left.
  // Returns whether a register that an event reads has changed.
  bool runRound(size_t round) {
    Memo memo;
    all_.followLatches(clock_, checkersRun_, result_.values, memo);
    std::vector<size_t> touched;
    std::unordered_set<size_t> isTouched;
    for (size_t i = 0; i < all_.events_.size(); ++i) {
      const Event& event = all_.events_[i];
      rise_[i] = constFalse();
      if (!active_[i] || round >= event.rounds ||
          (!anyChange_ &&
           std::none_of(
               event.reads.begin(), event.reads.end(),
               [&](size_t read) { return changed_.count(read) != 0; }))) {
        continue;
      }
      BoolExpr* signal =
          evaluate(event.signal.at(clock_), result_.values, memo).one;
      if ((event.isClock || event.ofChecker) && signal != result_.levels[i]) {
        rise_[i] = andExpr(signal, notExpr(result_.levels[i]));
        result_.levels[i] = signal;
      }
      if (!event.isClock) {
        level_[i] = signal;
        result_.active[i] = orExpr(result_.active[i], signal);
      } else if (rise_[i] == constFalse()) {
        continue;
      }
      for (const size_t var : event.registers) {
        const Register& reg = all_.registers_.at(var);
        if (reg.part != Part::Design) {
          addEdge(var, reg, event.isClock, rise_[i], memo);
        } else if (reg.followed && isTouched.insert(var).second) {
          touched.push_back(var);
        }
      }
    }
    std::vector<std::pair<size_t, Value>> values;
    for (const size_t var : touched) {
      values.emplace_back(var, valueAfterEvents(var, memo));
    }
    write(values);
    isFirst_ = false;
    anyChange_ = false;
    return changed_.size() != 0;
  }

  // A register that changes later: its event has come, and counts or not.
  void addEdge(size_t var, const Register& reg, bool isClock, BoolExpr* rise,
               Memo& memo) {
    if (isClock) {
      rise = andExpr(rise, !isFirst_ || before_ != nullptr ||
                                   !(reg.conditionBefore ||
                                     reg.readsInputOfClock)
                               ? evaluate(reg.condition.at(clock_),
                                          result_.values, memo)
                                     .one
                           : reg.readsInputOfClock
                               ? atInputs(*reg.clock, reg.condition).one
                               : BoolExpr::Var(*reg.conditionBefore));
    }
    if (rise != constFalse()) {
      const auto [edge, isNew] = edges_.emplace(var, rise);
      if (!isNew) {
        edge->second = orExpr(edge->second, rise);
      }
    }
  }

  // What an edge finds that new inputs make: those that its signal reads, and
  // everything else as it was.
  Value atInputs(size_t clock, const Formula& formula) const {
    // The same values for everything on one clock: made once.
    const auto [found, isNew] = atInputs_.try_emplace(clock);
    auto& [values, memo] = found->second;
    if (isNew) {
      values = first_;
      for (const size_t input : all_.events_[clock].otherInputs) {
        if (const auto bit = all_.inputBefore_.find(input);
            bit != all_.inputBefore_.end()) {
          values[input] = known(BoolExpr::Var(bit->second));
        }
      }
      all_.followLatches(clock_, false, values, memo);
    }
    return evaluate(formula.at(clock_), values, memo);
  }

  Value valueAfterEvents(size_t var, Memo& memo) const {
    const Register& reg = all_.registers_.at(var);
    if (!reg.clock && reg.writes.size() == 0 &&
        isConstant(reg.value.high, reg.value.low)) {
      return choose(result_.active[*reg.clear], known(reg.value.low),
                    valueIn(first_, var));
    }
    Value value = valueIn(result_.values, var);
    if (reg.clock && rise_[*reg.clock] != constFalse()) {
      value = choose(
          rise_[*reg.clock],
          !isFirst_ || before_ != nullptr
              ? evaluate(reg.data.at(clock_), result_.values, memo)
          : reg.readsInputOfClock ? atInputs(*reg.clock, reg.data)
                                  : known(BoolExpr::Var(*reg.dataBefore)),
          value);
    }
    for (const Write& write : reg.writes) {
      if (!write.clock || rise_[*write.clock] == constFalse()) {
        continue;
      }
      const auto now = [&](const Formula& formula) {
        return !isFirst_ || before_ != nullptr
                   ? evaluate(formula.at(clock_), result_.values, memo)
                   : atInputs(*write.clock, formula);
      };
      value = choose(andExpr(rise_[*write.clock], now(write.condition).one),
                     now(write.data), value);
    }
    if (reg.clear) {
      value = choose(level_[*reg.clear],
                     evaluate(reg.value.at(clock_), result_.values, memo),
                     value);
    }
    return value;
  }

  void write(const std::vector<std::pair<size_t, Value>>& values) {
    changed_.clear();
    for (const auto& [var, value] : values) {
      const Value old = valueIn(result_.values, var);
      if (value.one != old.one || value.zero != old.zero) {
        result_.values[var] = value;
        changed_.insert(var);
      }
    }
  }

  // The value from before the time step.
  Value sampled(const Register& reg) {
    return before_ == nullptr
               ? known(BoolExpr::Var(*reg.dataBefore))
               : evaluate(reg.data.at(before_->clock), before_->values,
                          beforeMemo_);
  }

  // The first part of the time step in which something has to change. Returns
  // false when there is none.
  bool runNextPart() {
    Part part = Part::Checker;
    for (const auto& [var, edge] : edges_) {
      part = std::min(part, all_.registers_.at(var).part);
    }
    if (part == Part::Checker &&
        (checkerTurns_ == all_.checkerTurns_ ||
         (edges_.size() == 0 && (checkersRun_ || !all_.hasCheckers_)))) {
      return false;
    }
    Memo memo;
    std::vector<std::pair<size_t, Value>> values;
    if (part == Part::Checker) {
      // What it computes from the design, and then its registers.
      ++checkerTurns_;
      checkersRun_ = true;
      all_.followLatches(clock_, true, result_.values, memo);
      for (const auto& [var, reg] : all_.registers_) {
        if (reg.part == part && (reg.clear || edges_.count(var) != 0)) {
          values.emplace_back(var, valueOfChecker(var, reg, memo));
        }
      }
    } else {
      for (const auto& [var, edge] : edges_) {
        if (const Register& reg = all_.registers_.at(var); reg.part == part) {
          values.emplace_back(
              var, choose(edge,
                          part == Part::Sample
                              ? sampled(reg)
                              : evaluate(reg.data.at(clock_), result_.values,
                                         memo),
                          valueIn(result_.values, var)));
        }
      }
    }
    std::erase_if(edges_, [&](const auto& edge) {
      return all_.registers_.at(edge.first).part == part;
    });
    write(values);
    anyChange_ = part == Part::Checker;
    return true;
  }

  // The event control of a checker's block is not sampled (17.5): its clear
  // counts when the block runs. A clear that has had no edge, being 1 from
  // the start values alone, has not run the block (9.4.2).
  Value valueOfChecker(size_t var, const Register& reg, Memo& memo) {
    Value value = valueIn(result_.values, var);
    BoolExpr* cleared =
        reg.clear && active_[*reg.clear]
            ? evaluate(all_.events_[*reg.clear].signal.at(clock_),
                       result_.values, memo)
                  .one
            : constFalse();
    if (const auto edge = edges_.find(var);
        edge != edges_.end() && edge->second != cleared &&
        (before_ != nullptr || reg.dataBefore)) {
      if (BoolExpr* loads = andExpr(edge->second, notExpr(cleared));
          loads != constFalse()) {
        value = choose(loads, sampled(reg), value);
      }
    }
    return choose(cleared, known(reg.value.low == nullptr ? constFalse()
                                                          : reg.value.low),
                  value);
  }

  const RegisterEvents& all_;
  const Clock clock_;
  const std::vector<bool>& active_;
  const Before* before_;
  Edges edges_;
  Settled& result_;
  const Values first_ = result_.values;
  // Whether each clear is active now, and where each signal rises now.
  std::vector<BoolExpr*> level_;
  std::vector<BoolExpr*> rise_;
  std::unordered_set<size_t> changed_;
  Memo beforeMemo_;
  // By clock, what atInputs() evaluates on.
  mutable std::unordered_map<size_t, std::pair<Values, Memo>> atInputs_;
  bool isFirst_ = true;
  // Whether more than the registers in `changed_` may have changed.
  bool anyChange_ = true;
  bool checkersRun_ = false;
  size_t checkerTurns_ = 0;
};

RegisterEvents::Settled RegisterEvents::settle(
    const Values& first, Clock clock, const std::vector<bool>& active,
    std::vector<BoolExpr*> levels, const Before* before, Edges edges) const {
  Settled result;
  result.values = first;
  result.active.assign(events_.size(), constFalse());
  result.levels = std::move(levels);
  TimeStep(*this, clock, active, before, std::move(edges), result).run();
  for (const auto& [var, reg] : registers_) {
    if (reg.followed) {
      result.values.emplace(var, valueIn(first, var));
    } else {
      result.values[var] =
          choose(result.active[*reg.clear], known(reg.value.low),
                 valueIn(first, var));
    }
  }
  return result;
}

std::optional<bool> RegisterEvents::startValue(size_t var) const {
  const auto reg = registers_.find(var);
  if (reg == registers_.end() || !reg->second.clear ||
      !isConstant(reg->second.value.high, reg->second.value.low) ||
      events_[*reg->second.clear].activeAtStart != constTrue()) {
    return std::nullopt;
  }
  return reg->second.value.low == constTrue();
}

void RegisterEvents::setClocks(
    const Expressions& nextLevels,
    const std::function<size_t(const std::string&)>& newState) {
  nextLevels_ = nextLevels;
  const auto keep = [&](const char* name, size_t id) {
    return newState(std::string("__kepler_") + name + "_before_" +
                    std::to_string(id) + "[0]");
  };
  for (size_t i = 0; i < events_.size(); ++i) {
    Event& event = events_[i];
    // Also through the latches: what they read is among the inputs.
    for (const size_t read : event.inputs) {
      event.readsClock = event.readsClock || nextLevels_.count(read) != 0;
    }
    readsClock_ = readsClock_ || event.readsClock;
    // A clear that follows inputs alone changes once when they change.
    if (!event.followsInput ||
        !(event.isClock || (event.ofChecker && event.reads.size() != 0))) {
      continue;
    }
    event.before = keep("clock", i);
    for (const size_t input : event.otherInputs) {
      // A clock has its level since the end of the step before.
      if (nextLevels_.count(input) == 0 && inputBefore_.count(input) == 0) {
        inputBefore_.emplace(input, keep("input", input));
      }
    }
    for (const size_t var : event.registers) {
      Register& reg = registers_.at(var);
      if ((!event.isClock && reg.part != Part::Checker) ||
          reg.writes.size() != 0) {
        continue;
      }
      if (!reg.dataBefore && reg.part != Part::ClockingEvent &&
          !(reg.part == Part::Design && reg.readsInputOfClock)) {
        reg.dataBefore = keep("data", var);
      }
      if (!reg.conditionBefore && !reg.readsInputOfClock &&
          reg.condition.low != nullptr && !isConstant(reg.condition.low)) {
        reg.conditionBefore = keep("condition", var);
      }
    }
  }
}

void RegisterEvents::show(Expressions& shown, BoolExpr* started) const {
  if (events_.size() == 0 && (!clockIsSignal_ || latches_.size() == 0)) {
    return;
  }
  // What the caller gives the inputs and the clocks.
  Expressions inputs;
  for (const auto& [var, value] : shown) {
    if (stateByVar_.count(var) == 0) {
      inputs.emplace(var, value);
    }
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  const auto withInputs = [&](BoolExpr* expr) {
    return substituteBoolExprVariableExpressions(expr, inputs, memo);
  };
  // After the first step only the inputs show something else than their
  // variable.
  Expressions laterInputs = inputs;
  for (const auto& [level, next] : nextLevels_) {
    laterInputs.erase(level);
  }
  std::unordered_map<BoolExpr*, BoolExpr*> laterMemo;
  const auto withLaterInputs = [&](BoolExpr* expr) {
    return substituteBoolExprVariableExpressions(expr, laterInputs, laterMemo);
  };
  std::vector<BoolExpr*> levels(events_.size(), constFalse());
  for (size_t i = 0; i < events_.size(); ++i) {
    if (events_[i].before) {
      levels[i] = BoolExpr::Var(*events_[i].before);
    }
  }
  const Settled later =
      settle({}, Clock::Low, stepEvents_, std::move(levels), nullptr);
  const auto show = [&](size_t var, BoolExpr* simple) {
    const auto own = shown.find(var);
    BoolExpr* state = own == shown.end() ? BoolExpr::Var(var) : own->second;
    BoolExpr* value = later.values.at(var).one;
    const Value start = start_.at(var);
    if (value == BoolExpr::Var(var) && isConstant(start.one) &&
        isConstant(start.zero)) {
      return;
    }
    if (simple != nullptr) {
      // The same in every step.
      value = iteExpr(withInputs(simple), registers_.at(var).value.low, state);
    } else {
      value = iteExpr(started, withLaterInputs(value),
                      orExpr(withInputs(start.one),
                             andExpr(notExpr(withInputs(start.zero)), state)));
    }
    shown[var] = value;
  };
  for (const size_t var : states_) {
    const auto found = registers_.find(var);
    if (found == registers_.end()) {
      continue;
    }
    const Register& reg = found->second;
    // A latch without a start value that the clear reads is unknown in the
    // first step: no edge there (IEEE 1800-2017, 9.4.2, table 9-2).
    const bool simple = !reg.clock && reg.writes.size() == 0 && reg.clear &&
                        events_[*reg.clear].reads.size() == 0 &&
                        events_[*reg.clear].latches.size() == 0 &&
                        !events_[*reg.clear].activeBefore &&
                        stepEvents_[*reg.clear] &&
                        isConstant(reg.value.high, reg.value.low);
    show(var, simple ? later.active[*reg.clear] : nullptr);
  }
  if (clockIsSignal_) {
    // In the first step an open latch follows what everything begins with, and
    // one that the start values open and an event closes keeps what it got.
    Values first;
    for (const auto& [var, value] : shown) {
      first.emplace(var, known(value));
    }
    std::unordered_map<BoolExpr*, Value> latchMemo;
    followLatches(Clock::Low, true, first, latchMemo);
    for (const Latch& latch : latches_) {
      const Value& start = start_.at(latch.var);
      shown[latch.var] =
          iteExpr(started, withLaterInputs(later.values.at(latch.var).one),
                  orExpr(withInputs(start.one),
                         andExpr(notExpr(withInputs(start.zero)),
                                 first.at(latch.var).one)));
    }
    return;
  }
  // A latch shows what its formula in the model says, unless an event of the
  // step changes what it reads.
  for (const Latch& latch : latches_) {
    if (stateByVar_.count(latch.var) != 0 &&
        std::any_of(latch.reads.begin(), latch.reads.end(), [&](size_t read) {
          const auto reg = registers_.find(read);
          return reg != registers_.end() &&
                 ((reg->second.clear && stepEvents_[*reg->second.clear]) ||
                  (reg->second.clock && stepEvents_[*reg->second.clock]));
        })) {
      show(latch.var, nullptr);
    }
  }
}

bool RegisterEvents::changesAtFallingEdge(size_t var) const {
  const auto& key = *stateByVar_.at(var);
  if (const auto event = model_.clockEventByStateKey.find(key);
      event != model_.clockEventByStateKey.end()) {
    return event->second.phase == ClockPhase::Neg;
  }
  const auto event = model_.memoryClockEventByKey.find(key);
  return event != model_.memoryClockEventByKey.end() &&
         event->second.phase == ClockPhase::Neg;
}

bool RegisterEvents::changesLater(size_t var) const {
  const auto reg = registers_.find(var);
  return reg != registers_.end() && reg->second.part != Part::Design;
}

void RegisterEvents::applyLevel(const Values& before, Clock clock,
                                Values& values) const {
  if (!readsClock_ && latches_.size() == 0) {
    return;
  }
  Values now = before;
  std::unordered_map<BoolExpr*, Value> memo;
  followLatches(clock, false, now, memo);
  for (const Latch& latch : latches_) {
    values[latch.var] = now.at(latch.var);
  }
  for (const size_t var : states_) {
    const auto reg = registers_.find(var);
    if (reg == registers_.end() || reg->second.part != Part::Design ||
        !reg->second.clear || !events_[*reg->second.clear].readsClock) {
      continue;
    }
    values[var] = choose(
        evaluate(events_[*reg->second.clear].signal.at(clock), now, memo).one,
        evaluate(reg->second.value.at(clock), now, memo),
        valueIn(values, var));
  }
}

// What the latches hold at the end of a step.
RegisterEvents::Values RegisterEvents::latchesOfStep() const {
  Values values;
  std::unordered_map<BoolExpr*, Value> memo;
  followLatches(Clock::Low, true, values, memo);
  return values;
}

// The registers after the rising edge of the clock, before a clear reads
// them.
RegisterEvents::Values RegisterEvents::afterRisingEdge() const {
  Values values = latchesOfStep();
  const Values before = values;
  for (const size_t var : states_) {
    const auto next =
        model_.nextStateExprByStateKey.find(*stateByVar_.at(var));
    if (changesAtFallingEdge(var) || changesLater(var) ||
        values.count(var) != 0 ||
        next == model_.nextStateExprByStateKey.end() ||
        next->second == nullptr) {
      continue;
    }
    // Before the edge the clock is low, for what reads it.
    const auto reg = registers_.find(var);
    values.emplace(
        var, known(reg != registers_.end() && reg->second.clear &&
                           events_[*reg->second.clear].readsClock
                       ? substituteBoolExprVariableExpressions(next->second,
                                                               whileLow_)
                       : next->second));
  }
  applyLevel(before, Clock::High, values);
  return values;
}

RegisterEvents::Settled RegisterEvents::settleRisingEdge(
    const std::vector<bool>& active) const {
  const Values step = latchesOfStep();
  const Before before{step, Clock::Low};
  return settle(afterRisingEdge(), Clock::High, active,
                levelsAt(Clock::High, before), &before,
                edgesOfClock(false, before));
}

// A clear that reads only registers of the falling edge, also through other
// such clears, is after the rising edge what it was before it. A clear acts
// when its signal rises (IEEE 1800-2017, 9.4.2): one that is 1 from the start
// of the trace, where a register without a start value has any value, has had
// no edge then, and its register still has what it started with.
std::vector<bool> RegisterEvents::waitsAtFirstRisingEdge() const {
  // By event: 1 while it is looked at, 2 where it waits.
  std::vector<int> found(events_.size(), 0);
  const std::function<bool(size_t)> waits = [&](size_t index) {
    if (found[index] != 0) {
      return found[index] == 2;
    }
    found[index] = 1;
    const Event& event = events_[index];
    if (event.isClock || event.readsClock || event.latches.size() != 0 ||
        event.reads.size() == 0) {
      return false;
    }
    for (const size_t read : event.reads) {
      if (!changesAtFallingEdge(read) || changesLater(read)) {
        return false;
      }
      const auto reg = registers_.find(read);
      if (reg != registers_.end() &&
          (reg->second.clock || reg->second.writes.size() != 0 ||
           (reg->second.clear && !waits(*reg->second.clear)))) {
        return false;
      }
    }
    found[index] = 2;
    return true;
  };
  std::vector<bool> waiting(events_.size());
  for (size_t i = 0; i < events_.size(); ++i) {
    waiting[i] = waits(i);
  }
  return waiting;
}

RegisterEvents::Values RegisterEvents::atFallingEdge(BoolExpr* started) const {
  std::vector<bool> active(events_.size(), true);
  Values values = settleRisingEdge(active).values;
  const std::vector<bool> waiting = waitsAtFirstRisingEdge();
  if (std::find(waiting.begin(), waiting.end(), true) == waiting.end()) {
    return values;
  }
  for (size_t i = 0; i < events_.size(); ++i) {
    active[i] = !waiting[i];
  }
  const Values first = settleRisingEdge(active).values;
  for (auto& [var, value] : values) {
    const auto other = first.find(var);
    if (other != first.end() && (other->second.one != value.one ||
                                 other->second.zero != value.zero)) {
      value = choose(started, value, other->second);
    }
  }
  return values;
}

// One cycle of the clock: the values of the step, the rising edge, the falling
// edge, which finds what the rising one has left (Herklotz, PhD thesis,
// Imperial College London, 2024, chapter 4, "Adding negative edge support"),
// and then the change of the inputs, which begins the next step. The events act
// after each of them.
RegisterEvents::Expressions RegisterEvents::nextValuesOfOneClock(
    BoolExpr* started) {
  Expressions next;
  if (!readsState_ && !readsClock_ && !settlesNext_) {
    return next;
  }
  const bool falling =
      settlesNext_ || readsClock_ ||
      std::any_of(states_.begin(), states_.end(),
                  [&](size_t var) { return changesAtFallingEdge(var); });
  // Without a falling edge the clears act on the same values at the begin of
  // the next step, and nothing has read the registers before.
  Values values = falling ? atFallingEdge(started) : afterRisingEdge();
  if (falling) {
    Expressions atEdge;
    for (const auto& [var, value] : values) {
      atEdge.emplace(var, value.one);
    }
    Values after = values;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    for (const size_t var : states_) {
      if (!changesAtFallingEdge(var) || changesLater(var) ||
          isPlaced_.count(var) != 0) {
        continue;
      }
      const auto& key = *stateByVar_.at(var);
      const auto own = model_.nextStateAtFallingEdgeByKey.find(key);
      const auto whole = model_.nextStateExprByStateKey.find(key);
      if (own != model_.nextStateAtFallingEdgeByKey.end()) {
        after[var] = known(
            substituteBoolExprVariableExpressions(own->second, atEdge, memo));
      } else if (whole != model_.nextStateExprByStateKey.end() &&
                 whole->second != nullptr) {
        after[var] = known(
            substituteBoolExprVariableExpressions(whole->second, atEdge, memo));
      }
    }
    applyLevel(values, Clock::Low, after);
    if (settlesNext_) {
      const Before before{values, Clock::High};
      Settled settled = settle(after, Clock::Low,
                               std::vector<bool>(events_.size(), true),
                               levelsAt(Clock::Low, before), &before,
                               edgesOfClock(true, before));
      keepBefore(settled);
      values = std::move(settled.values);
    } else {
      values = std::move(after);
    }
  }
  for (const size_t var : states_) {
    if (const auto value = values.find(var); value != values.end()) {
      next.emplace(var, value->second.one);
    }
  }
  return next;
}

// What the signals and the registers' data are before the inputs change.
void RegisterEvents::keepBefore(const Settled& settled) {
  std::unordered_map<BoolExpr*, Value> memo;
  const auto keep = [&](size_t bit, const Formula& formula) {
    keptValues_[bit] = evaluate(formula.low, settled.values, memo).one;
  };
  for (const Event& event : events_) {
    if (event.before) {
      keep(*event.before, event.signal);
    }
  }
  for (const auto& [input, bit] : inputBefore_) {
    keptValues_[bit] = BoolExpr::Var(input);
  }
  for (const auto& [_, reg] : registers_) {
    if (reg.dataBefore) {
      keep(*reg.dataBefore, reg.data);
    }
    if (reg.conditionBefore) {
      keep(*reg.conditionBefore, reg.condition);
    }
  }
}

// A change of the clocks: the registers and the clears that see it first, with
// the values of the step, and then the rounds of what these change. The
// inputs change afterwards, with the next step.
RegisterEvents::Expressions RegisterEvents::nextValues(BoolExpr* started) {
  if (!clockIsSignal_) {
    return nextValuesOfOneClock(started);
  }
  Values values;
  for (const auto& [var, level] : nextLevels_) {
    values.emplace(var, known(level));
  }
  const Values newLevels = values;
  std::unordered_map<BoolExpr*, Value> memo;
  // The latches see the new levels at once, before a register changes.
  Values followed = newLevels;
  std::unordered_map<BoolExpr*, Value> followedMemo;
  followLatches(Clock::Low, false, followed, followedMemo);
  // What an edge finds: the latches that make it as they are now, and
  // everything else as it was.
  const auto atEdge = [&](size_t clock, const Formula& formula) {
    const auto& latches = events_[clock].latches;
    const auto support = formula.low->getSupportVars();
    if (std::none_of(latches.begin(), latches.end(), [&](size_t var) {
          return support.count(var) != 0;
        })) {
      return evaluate(formula.low, newLevels, memo);
    }
    Values found = newLevels;
    for (const size_t var : latches) {
      found[var] = followed.at(var);
    }
    std::unordered_map<BoolExpr*, Value> own;
    return evaluate(formula.low, found, own);
  };
  std::vector<BoolExpr*> levels(events_.size(), constFalse());
  std::vector<BoolExpr*> active(events_.size(), constFalse());
  for (size_t i = 0; i < events_.size(); ++i) {
    const Event& event = events_[i];
    BoolExpr* now = event.signal.low;
    BoolExpr* signal =
        event.readsClock ? evaluate(now, followed, followedMemo).one : now;
    if (event.isClock) {
      levels[i] = signal;
      active[i] = signal == now ? constFalse() : andExpr(signal, notExpr(now));
    } else {
      levels[i] = now;
      active[i] = event.readsClock ? signal : constFalse();
    }
  }
  Edges edges;
  for (const size_t var : states_) {
    const auto& key = *stateByVar_.at(var);
    const auto next = model_.nextStateExprByStateKey.find(key);
    if (next == model_.nextStateExprByStateKey.end() ||
        next->second == nullptr) {
      continue;  // LCOV_EXCL_LINE
    }
    if (isPlaced_.count(var) != 0) {
      continue;  // A latch: settle() follows it.
    }
    const auto found = registers_.find(var);
    const Register* reg = found == registers_.end() ? nullptr : &found->second;
    const Value state = known(BoolExpr::Var(var));
    Value value = known(next->second);
    // Where the clock of the register has its edge, if that is known here.
    std::optional<BoolExpr*> edge;
    const auto edgeOfInput = [&](size_t input, bool rising) {
      BoolExpr* before = BoolExpr::Var(input);
      BoolExpr* after = nextLevels_.at(input);
      return rising ? andExpr(notExpr(before), after)
                    : andExpr(before, notExpr(after));
    };
    if (reg != nullptr && reg->clock) {
      edge = active[*reg->clock];
    } else {
      // On an edge of a clock input.
      const auto event = model_.clockEventByStateKey.find(key);
      const auto clock = model_.clockExprByStateKey.find(key);
      std::optional<size_t> input;
      if (event != model_.clockEventByStateKey.end()) {
        input = model_.inputVarByKey.at(event->second.domain);
      } else if (clock != model_.clockExprByStateKey.end() &&
                 clock->second->getOp() == Op::VAR) {
        input = clock->second->getId();
      }
      if (input && nextLevels_.count(*input) != 0) {
        edge = edgeOfInput(*input,
                           event == model_.clockEventByStateKey.end() ||
                               event->second.phase == ClockPhase::Pos);
      }
    }
    if (reg != nullptr && reg->part != Part::Design) {
      // It changes later, with what its event reads now.
      if (edge) {
        edge = andExpr(*edge, reg->clock
                                  ? atEdge(*reg->clock, reg->condition).one
                                  : reg->condition.low);
        if (*edge != constFalse()) {
          edges.emplace(var, *edge);
        }
      }
      continue;
    }
    if (reg != nullptr && reg->writes.size() != 0) {
      // The order of the ports decides between two edges at one time, which
      // the language leaves open (IEEE 1800-2017, 4.7).
      value = state;
      for (const Write& write : reg->writes) {
        const auto now = [&](const Formula& formula) {
          return write.clock ? atEdge(*write.clock, formula)
                             : evaluate(formula.low, newLevels, memo);
        };
        BoolExpr* const comes = write.clock
                                    ? active[*write.clock]
                                    : edgeOfInput(write.input, write.rising);
        value = choose(andExpr(comes, now(write.condition).one),
                       now(write.data), value);
      }
    } else if (reg != nullptr && reg->clock) {
      value = *edge == constFalse()
                  ? state
                  : choose(*edge, atEdge(*reg->clock, reg->data), state);
    } else if (edge) {
      value = choose(*edge, value, state);
    }
    if (reg != nullptr && reg->clear && active[*reg->clear] != constFalse()) {
      value = choose(active[*reg->clear],
                     evaluate(reg->value.low, followed, followedMemo), value);
    }
    values.emplace(var, value);
  }
  // A latch that a clock opens or closes finds the registers as they were.
  for (const Latch& latch : latches_) {
    values[latch.var] = followed.at(latch.var);
  }
  if (settlesNext_) {
    const Values step;
    const Before before{step, Clock::Low};
    Settled settled = settle(values, Clock::Low,
                             std::vector<bool>(events_.size(), true),
                             std::move(levels), &before, std::move(edges));
    keepBefore(settled);
    values = std::move(settled.values);
  }
  Expressions next;
  for (const size_t var : states_) {
    if (const auto value = values.find(var); value != values.end()) {
      next.emplace(var, value->second.one);
    }
  }
  return next;
}

RegisterEvents::Expressions RegisterEvents::valuesAtFallingEdge(
    BoolExpr* started) const {
  const Values values = readsState_ || readsClock_ || settlesNext_
                            ? atFallingEdge(started)
                            : afterRisingEdge();
  Expressions shown;
  for (const auto& [var, value] : values) {
    shown.emplace(var, value.one);
  }
  return shown;
}

}  // namespace KEPLER_FORMAL::SEC
