// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "model/StatefulCellDecomposition.h"

#include <algorithm>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>

#include "NLDB.h"
#include "NLException.h"
#include "NLLibrary.h"
#include "NLName.h"
#include "SNLDesign.h"
#include "SNLDesignModeling.h"
#include "SNLInstTerm.h"
#include "SNLInstance.h"
#include "SNLScalarNet.h"
#include "SNLScalarTerm.h"
#include "SNLTruthTable.h"

namespace KEPLER_FORMAL::SEC {

namespace {

using naja::NL::NLLibrary;
using naja::NL::NLName;
using naja::NL::SNLBitTerm;
using naja::NL::SNLDesign;
using naja::NL::SNLDesignModeling;
using naja::NL::SNLInstance;
using naja::NL::SNLScalarNet;
using naja::NL::SNLScalarTerm;
using naja::NL::SNLTerm;
using naja::NL::SNLTruthTable;
using Expression = SNLDesignModeling::BooleanExpression;
using Operator = Expression::Operator;

// Most inputs a split output may read, so its truth table stays small.
constexpr size_t MaxOutputLogicInputs = 12;

bool isStateReference(const Expression& expression) {
  if (!expression.isValid()) {
    return false;
  }
  const auto* node = &expression.nodes[expression.root];
  if (node->operation == Operator::Not && node->operands.size() == 1 &&
      node->operands.front() < expression.nodes.size()) {
    node = &expression.nodes[node->operands.front()];
  }
  return node->operation == Operator::State;
}

void collectTerms(const Expression& expression,
                  std::set<const SNLBitTerm*>& terms) {
  for (const auto& node : expression.nodes) {
    if (node.operation == Operator::Term && node.term != nullptr) {
      terms.insert(node.term);
    }
  }
}

void collectStates(const Expression& expression, std::set<size_t>& states) {
  for (const auto& node : expression.nodes) {
    if (node.operation == Operator::State) {
      states.insert(node.state);
    }
  }
}

template <typename TermMap>
Expression remapTerms(const Expression& expression, const TermMap& termMap) {
  Expression remapped = expression;
  for (auto& node : remapped.nodes) {
    if (node.operation == Operator::Term) {
      node.term = termMap.at(node.term);
    }
  }
  return remapped;
}

bool evaluate(const Expression& expression,
              Expression::NodeID id,
              const std::unordered_map<const SNLBitTerm*, bool>& terms,
              const std::map<size_t, bool>& states) {
  const auto& node = expression.nodes.at(id);
  switch (node.operation) {
    case Operator::Constant: return node.constant;
    case Operator::Term: return terms.at(node.term);
    case Operator::State: return states.at(node.state);
    case Operator::Not:
      return !evaluate(expression, node.operands.at(0), terms, states);
    case Operator::And:
      return std::all_of(node.operands.begin(), node.operands.end(),
          [&](auto operand) { return evaluate(expression, operand, terms, states); });
    case Operator::Or:
      return std::any_of(node.operands.begin(), node.operands.end(),
          [&](auto operand) { return evaluate(expression, operand, terms, states); });
    case Operator::Xor: {
      bool value = false;
      for (auto operand : node.operands) {
        value = value != evaluate(expression, operand, terms, states);
      }
      return value;
    }
  }
  return false;  // LCOV_EXCL_LINE
}

// Clock roles and arcs of a storage part, as the Liberty constructor sets
// them for a cell with a sequential model.
void addStorageArcs(const SNLDesignModeling::SequentialModel& model) {
  std::set<const SNLBitTerm*> clocks;
  collectTerms(model.clockedOn, clocks);
  std::set<const SNLBitTerm*> updates;
  for (const auto& state : model.states) {
    collectTerms(state.nextState, updates);
    for (const auto* expression :
         {state.clear ? &*state.clear : nullptr,
          state.preset ? &*state.preset : nullptr,
          state.asyncLoad ? &*state.asyncLoad : nullptr,
          state.asyncLoadData ? &*state.asyncLoadData : nullptr}) {
      if (expression != nullptr) {
        collectTerms(*expression, updates);
      }
    }
  }
  for (const auto* clock : clocks) {
    auto* clockTerm = const_cast<SNLBitTerm*>(clock);
    SNLDesignModeling::setTermRole(clockTerm, SNLDesignModeling::SNLTermRole::Clock);
    for (const auto* update : updates) {
      SNLDesignModeling::addInputsToClockArcs({const_cast<SNLBitTerm*>(update)}, clockTerm);
    }
    for (const auto& output : model.outputs) {
      SNLDesignModeling::setTermRole(output.term, SNLDesignModeling::SNLTermRole::DataOutput);
      SNLDesignModeling::addClockToOutputsArcs(clockTerm, {output.term});
    }
  }
}

NLLibrary* createUniqueLibrary(naja::NL::NLDB* db, NLLibrary::Type type,
                               const std::string& baseName) {
  std::string name = baseName;
  for (size_t index = 1; db->getLibrary(NLName(name)) != nullptr; ++index) {
    name = baseName + "_" + std::to_string(index);
  }
  return NLLibrary::create(db, type, NLName(name));
}

// Builds the hierarchical replacement of `primitive`: same terms, a storage
// instance `state` holding every state, and an instance `<output>_logic` for
// each output that is not the plain state.
SNLDesign* buildWrapper(SNLDesign* primitive,
                        NLLibrary* wrappers,
                        NLLibrary* parts) {
  const auto& model = SNLDesignModeling::getSequentialModel(primitive);
  const std::string cellName = primitive->getName().getString();

  auto* wrapper = SNLDesign::create(
      wrappers, SNLDesign::Type::Standard, primitive->getName());
  std::unordered_map<const SNLBitTerm*, SNLScalarTerm*> wrapperTerms;
  std::unordered_map<const SNLBitTerm*, SNLScalarNet*> wrapperNets;
  for (auto* term : primitive->getScalarTerms()) {
    auto* copy = SNLScalarTerm::create(
        wrapper, term->getID(), term->getDirection(), term->getName());
    wrapperTerms.emplace(term, copy);
    if (term->getDirection() == SNLTerm::Direction::Input) {
      auto* net = SNLScalarNet::create(wrapper, term->getName());
      copy->setNet(net);
      wrapperNets.emplace(term, net);
    }
  }

  // Storage part: the inputs the state update reads, one output per state.
  std::set<const SNLBitTerm*> storageReads;
  collectTerms(model.clockedOn, storageReads);
  for (const auto& state : model.states) {
    collectTerms(state.nextState, storageReads);
    for (const auto* expression :
         {state.clear ? &*state.clear : nullptr,
          state.preset ? &*state.preset : nullptr,
          state.asyncLoad ? &*state.asyncLoad : nullptr,
          state.asyncLoadData ? &*state.asyncLoadData : nullptr}) {
      if (expression != nullptr) {
        collectTerms(*expression, storageReads);
      }
    }
  }
  auto* storage = SNLDesign::create(
      parts, SNLDesign::Type::Primitive, NLName(cellName + "_state"));
  std::unordered_map<const SNLBitTerm*, SNLBitTerm*> storageTerms;
  for (auto* term : primitive->getScalarTerms()) {
    if (storageReads.count(term) != 0) {
      storageTerms.emplace(
          term, SNLScalarTerm::create(storage, SNLTerm::Direction::Input, term->getName()));
    }
  }
  SNLDesignModeling::SequentialModel storageModel;
  storageModel.kind = model.kind;
  storageModel.clockedOn = remapTerms(model.clockedOn, storageTerms);
  std::vector<SNLScalarTerm*> stateTerms;
  for (size_t index = 0; index < model.states.size(); ++index) {
    const auto& state = model.states[index];
    SNLDesignModeling::SequentialState copy;
    copy.nextState = remapTerms(state.nextState, storageTerms);
    if (state.clear) copy.clear = remapTerms(*state.clear, storageTerms);
    if (state.preset) copy.preset = remapTerms(*state.preset, storageTerms);
    if (state.asyncLoad) copy.asyncLoad = remapTerms(*state.asyncLoad, storageTerms);
    if (state.asyncLoadData) {
      copy.asyncLoadData = remapTerms(*state.asyncLoadData, storageTerms);
    }
    copy.clearPresetValue = state.clearPresetValue;
    storageModel.states.push_back(std::move(copy));
    auto* stateTerm = SNLScalarTerm::create(
        storage, SNLTerm::Direction::Output,
        NLName(model.states.size() == 1 ? "STATE" : "STATE" + std::to_string(index)));
    stateTerms.push_back(stateTerm);
    Expression stateExpression;
    stateExpression.root = stateExpression.addState(index);
    storageModel.outputs.push_back({stateTerm, stateExpression});
  }
  SNLDesignModeling::setSequentialModel(storage, storageModel);
  addStorageArcs(storageModel);

  auto* storageInstance = SNLInstance::create(wrapper, storage, NLName("state"));
  for (const auto& [term, storageTerm] : storageTerms) {
    storageInstance->getInstTerm(storageTerm)->setNet(wrapperNets.at(term));
  }
  std::vector<SNLScalarNet*> stateNets;
  for (size_t index = 0; index < stateTerms.size(); ++index) {
    // Anonymous: a cell pin may already use the state output's name.
    auto* net = SNLScalarNet::create(wrapper);
    storageInstance->getInstTerm(stateTerms[index])->setNet(net);
    stateNets.push_back(net);
  }

  // Output logic.
  for (const auto& output : model.outputs) {
    auto* wrapperOutput = wrapperTerms.at(output.term);
    const auto& root = output.function.nodes[output.function.root];
    if (root.operation == Operator::State) {
      wrapperOutput->setNet(stateNets.at(root.state));
      continue;
    }
    std::set<const SNLBitTerm*> reads;
    collectTerms(output.function, reads);
    std::set<size_t> states;
    collectStates(output.function, states);
    const std::string outputName = output.term->getName().getString();
    auto* logic = SNLDesign::create(
        parts, SNLDesign::Type::Primitive, NLName(cellName + "_" + outputName));
    // Truth table inputs in term order: the cell inputs, then the states.
    std::vector<std::pair<SNLScalarTerm*, const SNLBitTerm*>> inputTerms;
    std::vector<std::pair<SNLScalarTerm*, size_t>> stateInputs;
    for (auto* term : primitive->getScalarTerms()) {
      if (reads.count(term) != 0) {
        inputTerms.emplace_back(
            SNLScalarTerm::create(logic, SNLTerm::Direction::Input, term->getName()),
            term);
      }
    }
    for (auto state : states) {
      stateInputs.emplace_back(
          SNLScalarTerm::create(logic, SNLTerm::Direction::Input,
                                stateTerms.at(state)->getName()),
          state);
    }
    auto* logicOutput =
        SNLScalarTerm::create(logic, SNLTerm::Direction::Output, output.term->getName());
    const size_t inputCount = inputTerms.size() + stateInputs.size();
    // Bit i of a row index is the value of truth table input i.
    std::vector<bool> bits(size_t{1} << inputCount);
    for (size_t row = 0; row < bits.size(); ++row) {
      std::unordered_map<const SNLBitTerm*, bool> termValues;
      std::map<size_t, bool> stateValues;
      for (size_t i = 0; i < inputTerms.size(); ++i) {
        termValues[inputTerms[i].second] = (row >> i) & 1;
      }
      for (size_t i = 0; i < stateInputs.size(); ++i) {
        stateValues[stateInputs[i].second] = (row >> (inputTerms.size() + i)) & 1;
      }
      bits[row] = evaluate(output.function, output.function.root, termValues, stateValues);
    }
    const auto dependencies = SNLTruthTable::fullDependencies(inputCount);
    if (inputCount <= 6) {
      uint64_t mask = 0;
      for (size_t row = 0; row < bits.size(); ++row) {
        mask |= static_cast<uint64_t>(bits[row]) << row;
      }
      SNLDesignModeling::setTruthTable(
          logic, SNLTruthTable(static_cast<uint32_t>(inputCount), mask, dependencies));
    } else {
      SNLDesignModeling::setTruthTable(
          logic, SNLTruthTable(static_cast<uint32_t>(inputCount), bits, dependencies));
    }
    SNLDesignModeling::BitTerms logicInputs;
    for (const auto& [logicTerm, _] : inputTerms) logicInputs.push_back(logicTerm);
    for (const auto& [logicTerm, _] : stateInputs) logicInputs.push_back(logicTerm);
    if (!logicInputs.empty()) {
      SNLDesignModeling::addCombinatorialArcs(
          logicInputs, SNLDesignModeling::BitTerms{logicOutput});
    }

    auto* logicInstance = SNLInstance::create(
        wrapper, logic, NLName(outputName + "_logic"));
    for (const auto& [logicTerm, term] : inputTerms) {
      logicInstance->getInstTerm(logicTerm)->setNet(wrapperNets.at(term));
    }
    for (const auto& [logicTerm, state] : stateInputs) {
      logicInstance->getInstTerm(logicTerm)->setNet(stateNets.at(state));
    }
    auto* outputNet = SNLScalarNet::create(wrapper, output.term->getName());
    wrapperOutput->setNet(outputNet);
    logicInstance->getInstTerm(logicOutput)->setNet(outputNet);
  }
  return wrapper;
}

}  // namespace

bool StatefulCellDecomposition::needsDecomposition(const SNLDesign* primitive) {
  if (primitive == nullptr || !primitive->isPrimitive() ||
      !SNLDesignModeling::hasSequentialModel(primitive) ||
      SNLDesignModeling::hasSequentialModelFromParameters(primitive) ||
      SNLDesignModeling::hasMemoryInterface(primitive) ||
      !primitive->getBusTerms().empty() ||
      !primitive->getBundleTerms().empty()) {
    return false;
  }
  const auto& model = SNLDesignModeling::getSequentialModel(primitive);
  if (!model.isValid()) {
    return false;
  }
  std::unordered_set<const SNLBitTerm*> modeledOutputs;
  bool mixed = false;
  for (const auto& output : model.outputs) {
    if (output.term != nullptr && output.term->getDesign() == primitive &&
        dynamic_cast<const SNLScalarTerm*>(output.term) != nullptr &&
        output.function.isValid() && modeledOutputs.insert(output.term).second) {
      std::set<size_t> states;
      collectStates(output.function, states);
      if (!isStateReference(output.function) && !states.empty()) {
        std::set<const SNLBitTerm*> reads;
        collectTerms(output.function, reads);
        if (reads.size() + states.size() > MaxOutputLogicInputs ||
            std::any_of(states.begin(), states.end(),
                [&](size_t state) { return state >= model.states.size(); })) {
          return false;
        }
        mixed = true;
      }
      continue;
    }
    return false;
  }
  for (auto* term : primitive->getScalarTerms()) {
    if (term->getDirection() == SNLTerm::Direction::InOut ||
        (term->getDirection() == SNLTerm::Direction::Output &&
         modeledOutputs.count(term) == 0)) {
      return false;
    }
  }
  return mixed;
}

StatefulCellDecomposition::StatefulCellDecomposition(SNLDesign* top) {
  if (top == nullptr) {
    return;
  }
  std::vector<SNLInstance*> instances;
  std::unordered_set<SNLDesign*> visited;
  std::vector<SNLDesign*> pending{top};
  while (!pending.empty()) {
    auto* design = pending.back();
    pending.pop_back();
    if (design == nullptr || design->isPrimitive() || !visited.insert(design).second) {
      continue;
    }
    for (auto* instance : design->getInstances()) {
      auto* model = instance->getModel();
      if (needsDecomposition(model)) {
        instances.push_back(instance);
      } else {
        pending.push_back(model);
      }
    }
  }
  if (instances.empty()) {
    return;
  }

  std::unordered_map<SNLDesign*, SNLDesign*> wrapperByPrimitive;
  std::unordered_map<naja::NL::NLDB*, std::pair<NLLibrary*, NLLibrary*>> librariesByDB;
  for (auto* instance : instances) {
    auto* primitive = instance->getModel();
    auto [wrapperIt, inserted] = wrapperByPrimitive.try_emplace(primitive, nullptr);
    if (inserted) {
      auto* db = primitive->getDB();
      auto& libraries = librariesByDB[db];
      if (libraries.first == nullptr) {
        libraries.first = createUniqueLibrary(
            db, NLLibrary::Type::Standard, "kepler_formal_sec_split_cells");
        libraries.second = createUniqueLibrary(
            db, NLLibrary::Type::Primitives, "kepler_formal_sec_split_cell_parts");
        createdLibraries_.push_back(libraries.first);
        createdLibraries_.push_back(libraries.second);
      }
      wrapperIt->second = buildWrapper(primitive, libraries.first, libraries.second);
    }
    try {
      instance->setModel(wrapperIt->second);
      swapped_.emplace_back(instance, primitive);
    } catch (const naja::NL::NLException&) {
      // LCOV_EXCL_START
      // Interfaces are copied term by term, so this only guards against a
      // primitive whose terms cannot be reproduced; it stays unsplit.
      // LCOV_EXCL_STOP
    }
  }
}

StatefulCellDecomposition::~StatefulCellDecomposition() {
  for (auto it = swapped_.rbegin(); it != swapped_.rend(); ++it) {
    it->first->setModel(it->second);
  }
  // Wrappers first: they instantiate the parts.
  for (auto* library : createdLibraries_) {
    library->destroy();
  }
}

}  // namespace KEPLER_FORMAL::SEC
