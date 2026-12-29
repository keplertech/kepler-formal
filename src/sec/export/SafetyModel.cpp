// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "export/SafetyModel.h"

#include <optional>
#include <stdexcept>
#include <unordered_map>

#include "BoolExpr.h"
#include "kinduction/KInductionProblem.h"
#include "proof/TransitionExprResolver.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using Kind = SafetyModel::Kind;
using NodeId = SafetyModel::NodeId;

class Builder {
 public:
  explicit Builder(SafetyModel& model) : model_(model) {
    gate(Kind::False);
    gate(Kind::True);
  }

  NodeId gate(Kind kind, NodeId left = 0, NodeId right = 0) {
    if (model_.nodes.size() >= UINT32_MAX) {
      throw std::overflow_error("Lean export: too many gates");
    }
    model_.nodes.push_back({kind, left, right});
    return static_cast<NodeId>(model_.nodes.size() - 1);
  }

  void signal(Kind kind, size_t symbol, std::string name,
              std::vector<SafetyModel::Signal>& signals) {
    if (symbol < 2 || !nodeBySymbol_.emplace(symbol, model_.nodes.size()).second) {
      throw std::runtime_error("Lean export: invalid or duplicate symbol " +
                               std::to_string(symbol));
    }
    indexBySymbol_.emplace(symbol, signals.size());
    signals.push_back({symbol, gate(kind), std::move(name)});
  }

  bool known(size_t symbol) const { return nodeBySymbol_.contains(symbol); }
  NodeId node(size_t symbol) const { return nodeBySymbol_.at(symbol); }
  size_t index(size_t symbol) const { return indexBySymbol_.at(symbol); }

  NodeId expression(BoolExpr* root) {
    std::vector<BoolExpr*> stack{root};
    while (!stack.empty()) {
      BoolExpr* expr = stack.back();
      if (expr == nullptr || !expr->isValid()) {
        throw std::runtime_error("Lean export: invalid expression");
      }
      if (byExpression_.contains(expr)) {
        stack.pop_back();
        continue;
      }
      const Op op = expr->getOp();
      if (op == Op::VAR) {
        const size_t symbol = expr->getId();
        if (symbol >= 2 && !known(symbol)) {
          throw std::runtime_error("Lean export: unbound symbol " +
                                   std::to_string(symbol));
        }
        byExpression_.emplace(expr, symbol < 2 ? static_cast<NodeId>(symbol) : node(symbol));
        stack.pop_back();
        continue;
      }
      if (op != Op::NOT && op != Op::AND && op != Op::OR && op != Op::XOR) {
        throw std::runtime_error("Lean export: unsupported operator");
      }
      const auto left = byExpression_.find(expr->getLeft());
      const auto right =
          op == Op::NOT ? left : byExpression_.find(expr->getRight());
      if (left == byExpression_.end() || right == byExpression_.end()) {
        if (right == byExpression_.end()) {
          stack.push_back(op == Op::NOT ? expr->getLeft() : expr->getRight());
        }
        if (left == byExpression_.end()) {
          stack.push_back(expr->getLeft());
        }
        continue;
      }
      const NodeId a = left->second;
      const NodeId b = right->second;
      byExpression_.emplace(
          expr, op == Op::NOT   ? gate(Kind::Not, a)
                : op == Op::AND ? gate(Kind::And, a, b)
                : op == Op::OR  ? gate(Kind::Or, a, b)
                                : gate(Kind::Xor, a, b));
      stack.pop_back();
    }
    return byExpression_.at(root);
  }

 private:
  SafetyModel& model_;
  std::unordered_map<size_t, NodeId> nodeBySymbol_;
  std::unordered_map<size_t, size_t> indexBySymbol_;
  std::unordered_map<const BoolExpr*, NodeId> byExpression_;
};

}  // namespace

SafetyModel buildSafetyModel(const KInductionProblem& problem,
                             const std::map<size_t, std::string>& stateNames) {
  SafetyModel model;
  Builder builder(model);
  const auto nameOf = [&stateNames](size_t symbol, const char* fallback) {
    const auto name = stateNames.find(symbol);
    return name == stateNames.end() ? std::string(fallback) : name->second;
  };
  for (const auto& [symbols, owner] :
       {std::pair{&problem.state0Symbols, "design 0"},
        std::pair{&problem.state1Symbols, "design 1"},
        std::pair{&problem.auxiliaryStateSymbols, "monitor"}}) {
    for (const size_t symbol : *symbols) {
      builder.signal(Kind::State, symbol, nameOf(symbol, owner), model.states);
    }
  }
  for (size_t i = 0; i < problem.inputSymbols.size(); ++i) {
    builder.signal(Kind::Input, problem.inputSymbols[i],
                   i < problem.environmentInputNames.size()
                       ? problem.environmentInputNames[i]
                       : std::string("input"),
                   model.inputs);
  }
  for (const size_t symbol : problem.allSymbols) {
    if (symbol >= 2 && !builder.known(symbol)) {
      builder.signal(Kind::Input, symbol, "free signal", model.inputs);
    }
  }

  const TransitionExprResolver transitions(problem);
  for (const auto& state : model.states) {
    if (transitions.contains(state.symbol)) {
      model.next.push_back(builder.expression(transitions.at(state.symbol)));
      continue;
    }
    const auto primary = transitions.primaryByComplement().find(state.symbol);
    if (primary == transitions.primaryByComplement().end() ||
        !transitions.contains(primary->second)) {
      throw std::runtime_error("Lean export: no next value for state " +
                               std::to_string(state.symbol));
    }
    model.next.push_back(builder.gate(
        Kind::Not, builder.expression(transitions.at(primary->second))));
  }

  // The start rules are those of the BTOR2 export, which follow the search for
  // a concrete counterexample.
  if (problem.hasResetBootstrap() &&
      (problem.usesDualRailStateEncoding || !problem.hasCompleteInitialState())) {
    model.resetCycles = problem.resetBootstrapCycles;
  }
  if (model.resetCycles != 0) {
    for (const auto& [symbol, active] : problem.resetBootstrapInputs) {
      if (!builder.known(symbol) ||
          model.nodes[builder.node(symbol)].kind != Kind::Input) {
        throw std::runtime_error("Lean export: a reset port is not an input");
      }
      model.resetInputs.emplace_back(builder.index(symbol), active);
    }
    model.assumesFirstStep = problem.usesResetBootstrapObservationFrontier();
  } else {
    model.assumesFirstStep =
        problem.hasSequentialState() && !problem.hasCompleteInitialState();
  }
  const bool initialized =
      model.resetCycles != 0
          ? problem.usesDualRailStateEncoding
          : problem.hasSequentialState() && problem.hasExplicitInitialState() &&
                problem.initialCondition != nullptr;
  if (initialized) {
    for (const auto& [symbol, value] : problem.initialStateAssignments) {
      if (!builder.known(symbol) ||
          model.nodes[builder.node(symbol)].kind != Kind::State) {
        throw std::runtime_error("Lean export: a start value is not of a state");
      }
      const auto [entry, inserted] =
          model.startValues.emplace(builder.index(symbol), value);
      if (!inserted && entry->second != value) {
        throw std::runtime_error("Lean export: conflicting start values");
      }
    }
    if (model.startValues.empty() && model.resetCycles == 0 &&
        problem.initialCondition != BoolExpr::createTrue()) {
      model.startConditions.push_back(builder.expression(problem.initialCondition));
    }
  }

  // What the encoding says about the states of one step. It restricts the
  // start states only; that it stays true is part of what is proved.
  const auto startsAt = [&](size_t symbol) -> std::optional<bool> {
    const auto value = model.startValues.find(builder.index(symbol));
    return value == model.startValues.end() ? std::nullopt
                                            : std::optional<bool>(value->second);
  };
  const auto related = [&](size_t a, size_t b, bool complement) {
    model.encodingFacts.push_back({{a, true}, {b, complement}});
    model.encodingFacts.push_back({{a, false}, {b, !complement}});
    const auto first = startsAt(a);
    const auto second = startsAt(b);
    if (first && second && (*first != *second) == complement) {
      return;
    }
    const NodeId differ = builder.gate(Kind::Xor, builder.node(a), builder.node(b));
    model.startConditions.push_back(complement ? differ
                                               : builder.gate(Kind::Not, differ));
  };
  for (const auto* pairs :
       {&problem.complementedStatePairs0, &problem.complementedStatePairs1}) {
    for (const auto& [a, b] : *pairs) {
      related(a, b, true);
    }
  }
  for (const auto* pairs : {&problem.sameFrameStateEqualityPairs0,
                            &problem.sameFrameStateEqualityPairs1}) {
    for (const auto& [a, b] : *pairs) {
      related(a, b, false);
    }
  }
  for (const auto& rails : problem.dualRailStatePairs) {
    model.encodingFacts.push_back({{rails.mayBeOne, true}, {rails.mayBeZero, true}});
    model.rails.emplace_back(builder.index(rails.mayBeOne), builder.index(rails.mayBeZero));
    if (!startsAt(rails.mayBeOne).value_or(false) &&
        !startsAt(rails.mayBeZero).value_or(false)) {
      model.startConditions.push_back(builder.gate(
          Kind::Or, builder.node(rails.mayBeOne), builder.node(rails.mayBeZero)));
    }
  }

  if (problem.observedOutputExprs0.size() != problem.observedOutputExprs1.size()) {
    throw std::runtime_error("Lean export: unpaired outputs");
  }
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    model.outputs.push_back(i < problem.observedOutputNames.size()
                                ? problem.observedOutputNames[i]
                                : "output " + std::to_string(i));
    const NodeId a = builder.expression(problem.observedOutputExprs0[i]);
    const NodeId b = builder.expression(problem.observedOutputExprs1[i]);
    // A side that is the constant 1 holds the claim itself on the other side.
    model.mismatch.push_back(b == 1   ? builder.gate(Kind::Not, a)
                             : a == 1 ? builder.gate(Kind::Not, b)
                                      : builder.gate(Kind::Xor, a, b));
  }
  return model;
}

std::vector<uint8_t> statePolarity(const SafetyModel& model) {
  std::vector<uint8_t> polarity(model.nodes.size(), 0);
  for (size_t id = 0; id < model.nodes.size(); ++id) {
    const auto& node = model.nodes[id];
    const uint8_t left = polarity[node.left];
    const uint8_t both = left | polarity[node.right];
    switch (node.kind) {
      case Kind::State: polarity[id] = 1; break;
      case Kind::Not: polarity[id] = (left & 1) << 1 | left >> 1; break;
      case Kind::And:
      case Kind::Or: polarity[id] = both; break;
      case Kind::Xor: polarity[id] = both == 0 ? 0 : 3; break;
      default: break;
    }
  }
  return polarity;
}

}  // namespace KEPLER_FORMAL::SEC
