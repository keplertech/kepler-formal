// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "proof/StartState.h"

#include <cstdint>
#include <limits>
#include <unordered_set>

#include "BoolExpr.h"
#include "clocks/SecClockModel.h"
#include "proof/DualRailEncoding.h"

namespace KEPLER_FORMAL::SEC {
namespace {

constexpr uint32_t kNoGate = std::numeric_limits<uint32_t>::max();

// Whether a value can be 1 and whether it can be 0: both for the unknown value.
struct Rails {
  bool one = true;
  bool zero = true;

  static Rails of(bool value) { return {value, !value}; }
  bool isKnown() const { return one != zero; }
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
      signals_.push_back(var < 2 ? Rails::of(var == 1) : Rails{});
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
      signals_.push_back({});
      gateOf_.emplace(node, static_cast<uint32_t>(gates_.size() - 1));
      stack.pop_back();
    }
    return gateOf_.at(root);
  }

  // Whether one of the formulas added so far reads the variable.
  bool reads(size_t var) const { return leafOf_.contains(var); }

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
      signals_[i] = gate.op == Op::AND  ? Rails{a.one && b.one, a.zero || b.zero}
                    : gate.op == Op::OR ? Rails{a.one || b.one, a.zero && b.zero}
                                        : Rails{(a.one && b.zero) || (a.zero && b.one),
                                                (a.one && b.one) || (a.zero && b.zero)};
    }
    for (size_t i = 0; i < state_.size(); ++i) {
      values_[i] = signals_[next_[i]];
    }
  }

  // Per gate, whether it reads one of the state bits `marked`, directly or
  // through other state bits.
  std::vector<bool> reading(const std::vector<bool>& marked) const {
    std::vector<std::vector<uint32_t>> readers(gates_.size());
    for (uint32_t i = 0; i < gates_.size(); ++i) {
      for (const uint32_t read : {gates_[i].left, gates_[i].right}) {
        if (read != kNoGate) {
          readers[read].push_back(i);
        }
      }
    }
    std::vector<uint32_t> stack;
    for (size_t i = 0; i < state_.size(); ++i) {
      readers[next_[i]].push_back(state_[i]);
      if (marked[i]) {
        stack.push_back(state_[i]);
      }
    }
    std::vector<bool> result(gates_.size());
    while (stack.size() != 0) {
      const uint32_t gate = stack.back();
      stack.pop_back();
      if (!result[gate]) {
        result[gate] = true;
        stack.insert(stack.end(), readers[gate].begin(), readers[gate].end());
      }
    }
    return result;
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
  std::vector<Rails> signals_;
  std::unordered_map<size_t, uint32_t> leafOf_;
  std::unordered_map<BoolExpr*, uint32_t> gateOf_;
  std::vector<uint32_t> state_;
  std::vector<uint32_t> next_;
  std::vector<Rails> values_;
};

}  // namespace

std::vector<size_t> clocksOf(const StartStateRequest& request) {
  std::vector<size_t> result;
  std::array<std::unordered_set<size_t>, 2> clocks;
  for (size_t d = 0; d < 2; ++d) {
    const auto& model = *request.models[d];
    std::unordered_map<size_t, BoolExpr*> declared;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    for (const auto& [input, active] : request.resetInputs) {
      declared.emplace(model.inputVarByKey.at(request.inputs[input][d]),
                       active ? BoolExpr::createTrue() : BoolExpr::createFalse());
    }
    for (const auto& [_, pins] : model.pinsByStateKey) {
      if (pins.isLatch || pins.clock == nullptr) {
        continue;
      }
      const BoolExpr* pin =
          substituteBoolExprVariableExpressions(pins.clock, declared, memo);
      if (pin->getOp() == Op::NOT) {
        pin = pin->getLeft();
      }
      if (pin->getOp() == Op::VAR) {
        clocks[d].insert(pin->getId());
      }
    }
  }
  for (size_t i = 0; i < request.inputs.size(); ++i) {
    for (size_t d = 0; d < 2; ++d) {
      if (clocks[d].contains(request.models[d]->inputVarByKey.at(request.inputs[i][d]))) {
        result.push_back(i);
        break;
      }
    }
  }
  return result;
}

std::vector<size_t> namedNoClocks(const StartStateRequest& request) {
  std::vector<size_t> result = request.resetClocks;
  for (size_t d = 0; d < 2 && !result.empty(); ++d) {
    const auto& model = *request.models[d];
    std::unordered_set<const BoolExpr*> pinsRead;
    std::unordered_set<size_t> read;
    for (const auto& [_, pins] : model.pinsByStateKey) {
      if (pins.clock != nullptr && pinsRead.insert(pins.clock).second) {
        const auto vars = pins.clock->getSupportVars();
        read.insert(vars.begin(), vars.end());
      }
    }
    std::erase_if(result, [&](size_t input) {
      return read.contains(model.inputVarByKey.at(request.inputs[input][d]));
    });
  }
  if (result.empty()) {
    return result;
  }
  const std::array<Circuit, 2> circuits{Circuit(*request.models[0]), Circuit(*request.models[1])};
  std::erase_if(result, [&](size_t input) {
    return !circuits[0].reads(request.models[0]->inputVarByKey.at(request.inputs[input][0])) &&
           !circuits[1].reads(request.models[1]->inputVarByKey.at(request.inputs[input][1]));
  });
  return result;
}

StartState findStartState(const StartStateRequest& request) {
  StartState result;
  const bool hasReset = request.resetInputs.size() != 0 && request.resetCycles != 0;
  // One step before the first clock edge, and two for each clock cycle.
  const size_t resetSteps = hasReset ? 1 + 2 * request.resetCycles : 0;
  std::vector<bool> isKnownInput(request.inputs.size());
  if (hasReset) {
    result.clocks = clocksOf(request);
    result.runningClocks = request.resetClocks;
    if (request.resetClocks.size() == 0 && result.clocks.size() == 1) {
      result.runningClocks = result.clocks;
    }
  }
  for (const size_t clock : result.runningClocks) {
    isKnownInput[clock] = true;
  }
  for (const auto& [input, _] : request.resetInputs) {
    isKnownInput[input] = true;
  }
  for (size_t step = 0; step < resetSteps; ++step) {
    auto& values = result.resetTrace.emplace_back(request.inputs.size());
    for (const size_t clock : result.runningClocks) {
      values[clock] = step % 2 == 1;
    }
    for (const auto& [input, active] : request.resetInputs) {
      values[input] = active;
    }
  }

  std::vector<bool> isUnknown(request.outputs.size());
  std::array<std::vector<uint32_t>, 2> outputs;
  std::array<Circuit, 2> circuits{Circuit(*request.models[0]), Circuit(*request.models[1])};
  for (size_t d = 0; d < 2; ++d) {
    const auto& model = *request.models[d];
    Circuit& circuit = circuits[d];
    std::vector<uint32_t> inputs;
    for (const auto& keys : request.inputs) {
      inputs.push_back(circuit.leaf(model.inputVarByKey.at(keys[d])));
    }
    for (const auto& keys : request.outputs) {
      outputs[d].push_back(circuit.add(model.observedOutputExprByKey.at(keys[d])));
    }
    if (!hasReset) {
      for (size_t i = 0; i < model.stateBits.size(); ++i) {
        const auto it = model.initialStateValueByKey.find(model.stateBits[i]);
        if (it != model.initialStateValueByKey.end()) {
          circuit.state()[i] = Rails::of(it->second);
        }
      }
    }
    for (const auto& values : result.resetTrace) {
      for (size_t i = 0; i < inputs.size(); ++i) {
        circuit.set(inputs[i], isKnownInput[i] ? Rails::of(values[i]) : Rails{});
      }
      circuit.step();
    }
    // A state bit for the value of an input before the step is no register.
    std::unordered_map<SignalKey, SignalKey, SignalKeyHash> inputOfLevel;
    for (const auto& key : model.clockLevelInputs) {
      inputOfLevel.emplace(SequentialDesignModel::clockLevelStateKey(key), key);
    }
    // What a register shows after the reset can be known, or be the value of an
    // input, while its state bit is not: a clear acts, or a latch is open.
    std::unordered_map<size_t, BoolExpr*> known;
    std::unordered_map<BoolExpr*, BoolExpr*> memo;
    if (hasReset) {
      for (size_t i = 0; i < model.stateBits.size(); ++i) {
        if (const Rails value = circuit.state()[i]; value.isKnown()) {
          known.emplace(model.inputVarByKey.at(model.stateBits[i]),
                        value.one ? BoolExpr::createTrue() : BoolExpr::createFalse());
        }
      }
    }
    const auto isRead = [&](const SignalKey& key) {
      const auto shown = model.shownStateExprByStateKey.find(key);
      return shown == model.shownStateExprByStateKey.end() ||
             substituteBoolExprVariableExpressions(shown->second, known, memo)
                 ->getSupportVars()
                 .contains(model.inputVarByKey.at(key));
    };
    // Every state bit without a known value but the levels of inputs.
    std::vector<bool> unknown;
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      const SignalKey& key = model.stateBits[i];
      const auto level = inputOfLevel.find(key);
      const Rails value = circuit.state()[i];
      const bool isOpen = !hasReset || !value.isKnown();
      if (level != inputOfLevel.end() && isOpen) {
        result.openLevels[d].push_back(level->second);
      }
      result.reached[d].emplace(key, value.isKnown() ? std::optional(value.one) : std::nullopt);
      unknown.push_back(level == inputOfLevel.end() && !value.isKnown());
      if (unknown.back() && isRead(key)) {
        result.unknownState[d].push_back(key);
      }
    }
    const auto reads = circuit.reading(unknown);
    for (size_t i = 0; i < isUnknown.size(); ++i) {
      isUnknown[i] = isUnknown[i] || reads[outputs[d][i]];
    }
  }
  for (size_t i = 0; i < isUnknown.size(); ++i) {
    if (i < request.proved.size() && request.proved[i]) {
      continue;
    }
    isUnknown[i] = isUnknown[i] && !(request.staysKnown && request.staysKnown(result, i));
    (isUnknown[i] ? result.notCompared : result.compared).push_back(i);
  }
  for (size_t d = 0; d < 2; ++d) {
    Circuit& circuit = circuits[d];
    std::vector<uint32_t> roots;
    for (const size_t output : result.compared) {
      roots.push_back(outputs[d][output]);
    }
    const auto behind = circuit.stateBehind(roots);
    for (size_t i = 0; i < behind.size(); ++i) {
      if (behind[i]) {
        const Rails value = circuit.state()[i];
        result.state[d].emplace(request.models[d]->stateBits[i], value.isKnown() && value.one);
      }
    }
    // Both outputs of one register are state bits. Equal values in them would be
    // a state that the register cannot be in, and a proof from it would be empty.
    for (const auto& relation : request.models[d]->complementedStateRelations) {
      const auto value = result.state[d].find(relation.primaryKey);
      const auto inverse = result.state[d].find(relation.complementedKey);
      if (value != result.state[d].end() && inverse != result.state[d].end()) {
        if (result.reached[d].at(inverse->first).has_value()) {
          value->second = !inverse->second;
        } else {
          inverse->second = !value->second;
        }
      }
    }
  }
  return result;
}

namespace {

// The rails of a state bit, an input as 0 or 1, and anything else unknown.
class RailsOfState : public DualRailVariableMapper {
 public:
  DualRailBoolExpr mapVariable(size_t symbol) override {
    const auto it = rails.find(symbol);
    return it == rails.end() ? DualRailBoolExpr{BoolExpr::createTrue(), BoolExpr::createTrue()}
                             : it->second;
  }

  std::unordered_map<size_t, DualRailBoolExpr> rails;
};

}  // namespace

UnknownOutputCheck unknownOutputCheck(
    const SequentialDesignModel& model,
    const std::unordered_map<SignalKey, std::optional<bool>, SignalKeyHash>& reached,
    const SignalKey& output) {
  UnknownOutputCheck check;
  RailsOfState mapper;
  for (SequentialDesignModel* side : {&check.candidate, &check.reference}) {
    side->environmentInputs = model.environmentInputs;
    side->topInputKeys = model.environmentInputs;
    side->syntheticVarFloor = model.syntheticVarFloor;
    side->clockLevelInputs = model.clockLevelInputs;
    for (const auto& key : model.environmentInputs) {
      side->inputVarByKey.emplace(key, model.inputVarByKey.at(key));
      side->displayNameByKey.emplace(key, model.displayNameByKey.at(key));
    }
    side->observedOutputs = side->allObservedOutputs = side->topOutputKeys = {output};
    side->displayNameByKey.emplace(output, model.displayNameByKey.at(output));
  }
  for (const auto& key : model.environmentInputs) {
    BoolExpr* input = BoolExpr::Var(model.inputVarByKey.at(key));
    mapper.rails.emplace(input->getId(), DualRailBoolExpr{input, BoolExpr::Not(input)});
  }

  std::unordered_map<size_t, const SignalKey*> stateOf;
  for (const auto& key : model.stateBits) {
    stateOf.emplace(model.inputVarByKey.at(key), &key);
  }
  std::vector<const SignalKey*> behind;
  const auto read = [&](const BoolExpr* expr) {
    for (const size_t var : expr->getSupportVars()) {
      if (const auto it = stateOf.find(var); it != stateOf.end()) {
        behind.push_back(it->second);
        stateOf.erase(it);
      }
    }
  };
  BoolExpr* const shown = model.observedOutputExprByKey.at(output);
  read(shown);
  for (size_t i = 0; i < behind.size(); ++i) {
    read(model.nextStateExprByStateKey.at(*behind[i]));
  }

  auto& candidate = check.candidate;
  size_t nextVar = model.nextSyntheticVarID();
  const auto zeroRail = [](const SignalKey& key) {
    SignalKey rail{{uint64_t{1} << 56}, key.second};
    rail.first.insert(rail.first.end(), key.first.begin(), key.first.end());
    return rail;
  };
  for (const SignalKey* key : behind) {
    const std::optional<bool> value = reached.at(*key);
    const std::string& name = model.displayNameByKey.at(*key);
    DualRailBoolExpr rails;
    for (const bool one : {true, false}) {
      const SignalKey rail = one ? *key : zeroRail(*key);
      const size_t var = one ? model.inputVarByKey.at(*key) : nextVar++;
      candidate.stateBits.push_back(rail);
      candidate.inputVarByKey.emplace(rail, var);
      candidate.displayNameByKey.emplace(rail, name + (one ? "#1" : "#0"));
      candidate.initialStateValueByKey.emplace(rail, !value.has_value() || *value == one);
      (one ? rails.mayBeOne : rails.mayBeZero) = BoolExpr::Var(var);
    }
    mapper.rails.emplace(model.inputVarByKey.at(*key), rails);
  }
  std::unordered_map<BoolExpr*, DualRailBoolExpr> memo;
  for (const SignalKey* key : behind) {
    const DualRailBoolExpr next =
        buildDualRailBoolExpr(model.nextStateExprByStateKey.at(*key), mapper, memo);
    candidate.nextStateExprByStateKey.emplace(*key, next.mayBeOne);
    candidate.nextStateExprByStateKey.emplace(zeroRail(*key), next.mayBeZero);
  }
  const DualRailBoolExpr value = buildDualRailBoolExpr(shown, mapper, memo);
  candidate.observedOutputExprByKey.emplace(
      output, BoolExpr::Not(BoolExpr::And(value.mayBeOne, value.mayBeZero)));
  check.reference.observedOutputExprByKey.emplace(output, BoolExpr::createTrue());
  return check;
}

}  // namespace KEPLER_FORMAL::SEC
