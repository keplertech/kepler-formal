// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "proof/StartState.h"

#include <algorithm>
#include <bit>
#include <cstdio>
#include <limits>
#include <random>
#include <unordered_set>

#include "BoolExpr.h"

namespace KEPLER_FORMAL::SEC {
namespace {

constexpr uint32_t kNoGate = std::numeric_limits<uint32_t>::max();
constexpr uint64_t kAll = ~uint64_t{0};

// A value in each of 64 runs: whether it can be 1 and whether it can be 0.
// Both bits set is the unknown value.
struct Rails {
  uint64_t one = kAll;
  uint64_t zero = kAll;
};

// The formulas of one design as gates, each after the ones it reads.
class Circuit {
 public:
  explicit Circuit(const SequentialDesignModel& model) {
    for (const auto& key : model.stateBits) {
      state_.push_back(leaf(model.inputVarByKey.at(key)));
      next_.push_back(add(model.nextStateExprByStateKey.at(key)));
    }
    values_.resize(state_.size());
  }

  uint32_t leaf(size_t var) {
    const auto [it, isNew] = leafOf_.try_emplace(var, static_cast<uint32_t>(gates_.size()));
    if (isNew) {
      gates_.push_back({Op::VAR});
    }
    return it->second;
  }

  uint32_t add(BoolExpr* root) {
    std::vector<BoolExpr*> stack{root};
    while (stack.size() != 0) {
      BoolExpr* node = stack.back();
      if (gateOf_.contains(node)) {
        stack.pop_back();
        continue;
      }
      if (node->getOp() == Op::VAR) {
        gateOf_.emplace(node, leaf(node->getId()));
        stack.pop_back();
        continue;
      }
      const size_t before = stack.size();
      for (BoolExpr* child : {node->getLeft(), node->getRight()}) {
        if (child != nullptr && !gateOf_.contains(child)) {
          stack.push_back(child);
        }
      }
      if (stack.size() != before) {
        continue;
      }
      gates_.push_back({node->getOp(), gateOf_.at(node->getLeft()),
                        node->getRight() == nullptr ? kNoGate : gateOf_.at(node->getRight())});
      gateOf_.emplace(node, static_cast<uint32_t>(gates_.size() - 1));
      stack.pop_back();
    }
    return gateOf_.at(root);
  }

  // Once all formulas are in: who reads each gate, a state bit reading its
  // next value.
  void connect() {
    signals_.assign(gates_.size(), Rails{});
    for (const auto& [constant, value] : {std::pair{0, Rails{0, kAll}}, {1, Rails{kAll, 0}}}) {
      if (const auto it = leafOf_.find(constant); it != leafOf_.end()) {
        signals_[it->second] = value;
      }
    }
    readers_.assign(gates_.size(), {});
    for (uint32_t i = 0; i < gates_.size(); ++i) {
      if (gates_[i].op != Op::VAR) {
        readers_[gates_[i].left].push_back(i);
        if (gates_[i].right != kNoGate) {
          readers_[gates_[i].right].push_back(i);
        }
      }
    }
    for (size_t i = 0; i < state_.size(); ++i) {
      readers_[next_[i]].push_back(state_[i]);
    }
  }

  size_t size() const { return gates_.size(); }
  std::vector<Rails>& state() { return values_; }
  void set(uint32_t leaf, Rails value) { signals_[leaf] = value; }

  // One step: the state takes its next values.
  void step() {
    for (size_t i = 0; i < state_.size(); ++i) {
      signals_[state_[i]] = values_[i];
    }
    for (size_t i = 0; i < gates_.size(); ++i) {
      const Gate& gate = gates_[i];
      if (gate.op == Op::VAR) {
        continue;
      }
      const Rails a = signals_[gate.left];
      if (gate.op == Op::NOT) {
        signals_[i] = {a.zero, a.one};
        continue;
      }
      const Rails b = signals_[gate.right];
      signals_[i] = gate.op == Op::AND  ? Rails{a.one & b.one, a.zero | b.zero}
                    : gate.op == Op::OR ? Rails{a.one | b.one, a.zero & b.zero}
                                        : Rails{(a.one & b.zero) | (a.zero & b.one),
                                                (a.one & b.one) | (a.zero & b.zero)};
    }
    for (size_t i = 0; i < state_.size(); ++i) {
      values_[i] = signals_[next_[i]];
    }
  }

  // Per gate, the runs in which a state bit behind it is unknown.
  const std::vector<uint64_t>& unknownBehind() {
    std::vector<uint64_t> unknown;
    for (const Rails& value : values_) {
      unknown.push_back(value.one & value.zero);
    }
    return behind(unknown);
  }

  // Per gate, the runs that `marks` gives for a state bit behind it, behind it
  // directly or through other state bits.
  const std::vector<uint64_t>& behind(const std::vector<uint64_t>& marks) {
    behind_.assign(gates_.size(), 0);
    std::vector<uint32_t> stack;
    for (size_t i = 0; i < state_.size(); ++i) {
      if ((behind_[state_[i]] = marks[i]) != 0) {
        stack.push_back(state_[i]);
      }
    }
    while (stack.size() != 0) {
      const uint32_t gate = stack.back();
      stack.pop_back();
      for (const uint32_t reader : readers_[gate]) {
        if ((behind_[gate] & ~behind_[reader]) != 0) {
          behind_[reader] |= behind_[gate];
          stack.push_back(reader);
        }
      }
    }
    return behind_;
  }

  // Whether each state bit is behind one of the gates `roots`.
  std::vector<bool> stateBehind(const std::vector<uint32_t>& roots) const {
    std::unordered_map<uint32_t, size_t> stateOf;
    for (size_t i = 0; i < state_.size(); ++i) {
      stateOf.emplace(state_[i], i);
    }
    std::vector<bool> seen(gates_.size());
    std::vector<bool> result(state_.size());
    std::vector<uint32_t> stack = roots;
    while (stack.size() != 0) {
      const uint32_t at = stack.back();
      stack.pop_back();
      if (seen[at]) {
        continue;
      }
      seen[at] = true;
      if (gates_[at].op != Op::VAR) {
        stack.push_back(gates_[at].left);
        if (gates_[at].right != kNoGate) {
          stack.push_back(gates_[at].right);
        }
      } else if (const auto it = stateOf.find(at); it != stateOf.end()) {
        result[it->second] = true;
        stack.push_back(next_[it->second]);
      }
    }
    return result;
  }

 private:
  struct Gate {
    Op op = Op::VAR;
    uint32_t left = kNoGate;
    uint32_t right = kNoGate;
  };

  std::vector<Gate> gates_;
  std::unordered_map<size_t, uint32_t> leafOf_;
  std::unordered_map<BoolExpr*, uint32_t> gateOf_;
  std::vector<uint32_t> state_;
  std::vector<uint32_t> next_;
  std::vector<Rails> values_;
  std::vector<Rails> signals_;
  std::vector<std::vector<uint32_t>> readers_;
  std::vector<uint64_t> behind_;
};

class Search {
 public:
  explicit Search(const StartStateSearch& search)
      : search_(search), circuits_{Circuit(*search.models[0]), Circuit(*search.models[1])} {
    for (size_t d = 0; d < 2; ++d) {
      const auto& model = *search.models[d];
      for (const auto& keys : search.outputs) {
        outputs_[d].push_back(circuits_[d].add(model.observedOutputExprByKey.at(keys[d])));
      }
      for (const auto& keys : search.inputs) {
        inputs_[d].push_back(circuits_[d].leaf(model.inputVarByKey.at(keys[d])));
      }
      circuits_[d].connect();
    }
    findClocks();
    resetSteps_ = search.resetInputs.size() == 0 || search.resetCycles == 0
                      ? 0
                      : 1 + 2 * search.resetCycles;
  }

  StartStates run(bool diagnostics) {
    StartStates result;
    result.unknownAfterReset = afterResetAlone(result);
    startValues();
    std::mt19937_64 random(1);
    // An input is 1 with a probability of 1/8, 1/2 or 7/8, one of them in each
    // run, so that a reset input that nobody declared rests in some runs.
    std::vector<uint64_t> seldom(inputs_[0].size());
    std::vector<uint64_t> often(seldom.size());
    for (size_t i = 0; i < seldom.size(); ++i) {
      const uint64_t biased = random();
      const uint64_t high = random();
      seldom[i] = biased & ~high;
      often[i] = biased & high;
    }
    // In these runs every clock moves in every step.
    constexpr uint64_t kSteadyClocks = 0xffffffffffff;
    // The inputs of every step, and what each look found: the outputs that are
    // started up, by run.
    std::vector<std::vector<uint64_t>> trace;
    std::vector<std::pair<size_t, std::vector<uint64_t>>> looks;
    uint64_t work = 0;
    for (size_t step = 0;; ++step) {
      const bool last = step == resetSteps_ + search_.steps || work >= search_.work;
      if (last || (step >= resetSteps_ && isLook(step - resetSteps_))) {
        looks.emplace_back(step, startedUp());
        if (last || coversAll(looks.back().second)) {
          break;
        }
      }
      std::vector<uint64_t> word(seldom.size());
      for (size_t i = 0; i < word.size(); ++i) {
        const uint64_t fair = random();
        const uint64_t oneInEight = fair & random() & random();
        word[i] = (fair & ~(seldom[i] | often[i])) | (oneInEight & seldom[i]) |
                  (~oneInEight & often[i]);
        if (isClock_[i]) {
          const uint64_t steady = step < resetSteps_ ? kAll : kSteadyClocks;
          word[i] = step == 0 ? 0 : (~trace.back()[i] & steady) | (fair & ~steady);
        }
      }
      if (resetSteps_ != 0) {
        for (const auto& [input, active] : search_.resetInputs) {
          word[input] = active == (step < resetSteps_) ? kAll : 0;
        }
      }
      drive(word);
      trace.push_back(std::move(word));
      work += circuits_[0].size() + circuits_[1].size();
    }
    collect(trace, looks, result);
    if (diagnostics) {
      size_t steps = 0;
      for (const auto& found : result.found) {
        steps = std::max(steps, found.inputs.size());
      }
      printf("SEC summary: start_state outputs=%zu not_found=%zu sequences=%zu longest=%zu "
             "steps=%zu gates=%zu\n",
             search_.outputs.size(), result.notFound.size(), result.found.size(), steps,
             trace.size(), circuits_[0].size() + circuits_[1].size());
      fflush(stdout);
    }
    return result;
  }

 private:
  static bool isLook(size_t step) { return step % 64 == 0 || std::has_single_bit(step); }

  // The inputs to move in every step: the clocks, or without a recognized
  // one every input that a clock pin reads, a reset aside.
  void findClocks() {
    isClock_.assign(search_.inputs.size(), false);
    std::vector<bool> isRead(search_.inputs.size());
    for (size_t d = 0; d < 2; ++d) {
      const auto& model = *search_.models[d];
      const std::unordered_set<size_t> clocks(model.clockCarrierVarIDs.begin(),
                                              model.clockCarrierVarIDs.end());
      const std::unordered_set<SignalKey, SignalKeyHash> levels(model.clockLevelInputs.begin(),
                                                                model.clockLevelInputs.end());
      for (size_t i = 0; i < search_.inputs.size(); ++i) {
        const SignalKey& key = search_.inputs[i][d];
        isRead[i] = isRead[i] || levels.contains(key);
        isClock_[i] = isClock_[i] ||
                      (levels.contains(key) && clocks.contains(model.inputVarByKey.at(key)));
      }
    }
    for (const auto& [input, _] : search_.resetInputs) {
      isClock_[input] = false;
      isRead[input] = false;
    }
    if (std::find(isClock_.begin(), isClock_.end(), true) == isClock_.end()) {
      isClock_ = std::move(isRead);
    }
  }

  // Every register at its declared start value, or unknown without one. Before
  // the first step the inputs that clock pins read are low (addInputLevels).
  void startValues() {
    for (size_t d = 0; d < 2; ++d) {
      const auto& model = *search_.models[d];
      for (size_t i = 0; i < model.stateBits.size(); ++i) {
        const auto it = model.initialStateValueByKey.find(model.stateBits[i]);
        circuits_[d].state()[i] = it == model.initialStateValueByKey.end() ? Rails{}
                                  : it->second                             ? Rails{kAll, 0}
                                                                           : Rails{0, kAll};
      }
    }
  }

  // Per output, whether a register behind it has a declared start value.
  std::vector<bool> readsStartValue() {
    std::vector<bool> result(search_.outputs.size());
    for (size_t d = 0; d < 2; ++d) {
      const auto& model = *search_.models[d];
      std::unordered_set<SignalKey, SignalKeyHash> levels;
      for (const auto& key : model.clockLevelInputs) {
        levels.insert(SequentialDesignModel::clockLevelStateKey(key));
      }
      std::vector<uint64_t> marks;
      for (const auto& key : model.stateBits) {
        marks.push_back(model.initialStateValueByKey.contains(key) && !levels.contains(key) ? 1
                                                                                            : 0);
      }
      const auto& marked = circuits_[d].behind(marks);
      for (size_t i = 0; i < result.size(); ++i) {
        result[i] = result[i] || marked[outputs_[d][i]] != 0;
      }
    }
    return result;
  }

  void drive(const std::vector<uint64_t>& word) {
    for (size_t d = 0; d < 2; ++d) {
      for (size_t i = 0; i < word.size(); ++i) {
        circuits_[d].set(inputs_[d][i], {word[i], ~word[i]});
      }
      circuits_[d].step();
    }
  }

  // Per output, the runs in which every state bit behind it is known.
  std::vector<uint64_t> startedUp() {
    std::vector<uint64_t> result(search_.outputs.size(), kAll);
    for (size_t d = 0; d < 2; ++d) {
      const auto& unknown = circuits_[d].unknownBehind();
      for (size_t i = 0; i < result.size(); ++i) {
        result[i] &= ~unknown[outputs_[d][i]];
      }
    }
    return result;
  }

  static bool coversAll(const std::vector<uint64_t>& started) {
    uint64_t runs = kAll;
    for (const uint64_t word : started) {
      runs &= word;
    }
    return runs != 0;
  }

  // What the declared start values and the declared reset give alone, with
  // every other input but the clocks unknown.
  std::vector<bool> afterResetAlone(StartStates& result) {
    startValues();
    std::vector<Rails> values(search_.inputs.size());
    for (const auto& [input, active] : search_.resetInputs) {
      values[input] = active ? Rails{kAll, 0} : Rails{0, kAll};
    }
    for (size_t step = 0; step < resetSteps_; ++step) {
      for (size_t d = 0; d < 2; ++d) {
        for (size_t i = 0; i < values.size(); ++i) {
          circuits_[d].set(inputs_[d][i], !isClock_[i]    ? values[i]
                                          : step % 2 == 1 ? Rails{kAll, 0}
                                                          : Rails{0, kAll});
        }
        circuits_[d].step();
      }
    }
    for (size_t d = 0; d < 2; ++d) {
      for (size_t i = 0; i < search_.models[d]->stateBits.size(); ++i) {
        const Rails value = circuits_[d].state()[i];
        if ((value.one & value.zero) != 0) {
          result.unknownStateAfterReset[d].push_back(search_.models[d]->stateBits[i]);
        }
      }
    }
    std::vector<bool> unknown;
    for (const uint64_t started : startedUp()) {
      unknown.push_back(started != kAll);
    }
    return unknown;
  }

  // Shares the outputs out to as few runs as a greedy choice needs, each cut
  // off at the first look that has them all. What the declared start values, or
  // the declared reset after them, make known is compared from there: no input
  // needs to bring such a state back later.
  void collect(const std::vector<std::vector<uint64_t>>& trace,
               const std::vector<std::pair<size_t, std::vector<uint64_t>>>& looks,
               StartStates& result) {
    const auto& first = looks.front().second;
    const auto& final = looks.back().second;
    const auto fromStartValue = readsStartValue();
    bool atOnce = false;
    for (size_t i = 0; i < first.size(); ++i) {
      atOnce = atOnce || (first[i] != 0 && fromStartValue[i]);
    }
    std::vector<size_t> early;
    std::vector<size_t> open;
    for (size_t i = 0; i < final.size(); ++i) {
      (final[i] == 0 ? result.notFound : atOnce && first[i] != 0 ? early : open).push_back(i);
    }
    struct Chosen {
      size_t run = 0;
      size_t step = 0;
    };
    std::vector<Chosen> chosen;
    const auto choose = [&](std::vector<size_t>& outputs, const std::vector<uint64_t>& started) {
      while (outputs.size() != 0) {
        size_t best = 0;
        size_t bestCount = 0;
        for (size_t run = 0; run < 64; ++run) {
          const size_t count = std::count_if(outputs.begin(), outputs.end(),
                                             [&](size_t i) { return (started[i] >> run) & 1; });
          if (count > bestCount) {
            best = run;
            bestCount = count;
          }
        }
        StartState found;
        std::erase_if(outputs, [&](size_t i) {
          if (((started[i] >> best) & 1) == 0) {
            return false;
          }
          found.outputs.push_back(i);
          return true;
        });
        const auto look = std::find_if(looks.begin(), looks.end(), [&](const auto& candidate) {
          return std::all_of(found.outputs.begin(), found.outputs.end(),
                             [&](size_t i) { return (candidate.second[i] >> best) & 1; });
        });
        chosen.push_back({best, look->first});
        result.found.push_back(std::move(found));
      }
    };
    choose(early, first);
    choose(open, final);
    // The states: the chosen runs once more.
    startValues();
    for (size_t step = 0; step <= trace.size(); ++step) {
      for (size_t i = 0; i < chosen.size(); ++i) {
        if (chosen[i].step == step) {
          readState(chosen[i].run, result.found[i]);
        } else if (chosen[i].step > step) {
          auto& values = result.found[i].inputs.emplace_back();
          for (const uint64_t word : trace[step]) {
            values.push_back((word >> chosen[i].run) & 1);
          }
        }
      }
      if (step == trace.size() ||
          std::all_of(chosen.begin(), chosen.end(),
                      [&](const Chosen& run) { return run.step <= step; })) {
        break;
      }
      drive(trace[step]);
    }
  }

  void readState(size_t run, StartState& found) {
    for (size_t d = 0; d < 2; ++d) {
      std::vector<uint32_t> roots;
      for (const size_t output : found.outputs) {
        roots.push_back(outputs_[d][output]);
      }
      const auto behind = circuits_[d].stateBehind(roots);
      for (size_t i = 0; i < behind.size(); ++i) {
        if (behind[i]) {
          found.state[d].emplace(search_.models[d]->stateBits[i],
                                 (circuits_[d].state()[i].one >> run) & 1);
        }
      }
    }
  }

  const StartStateSearch& search_;
  std::array<Circuit, 2> circuits_;
  std::array<std::vector<uint32_t>, 2> inputs_;
  std::array<std::vector<uint32_t>, 2> outputs_;
  std::vector<bool> isClock_;
  size_t resetSteps_ = 0;
};

}  // namespace

StartStates findStartStates(const StartStateSearch& search, bool diagnostics) {
  return Search(search).run(diagnostics);
}

}  // namespace KEPLER_FORMAL::SEC
