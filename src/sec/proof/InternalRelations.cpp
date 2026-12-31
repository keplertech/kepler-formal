// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "proof/InternalRelations.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "common/BoolExprUtils.h"
#include "common/SecDiag.h"
#include "model/SequentialDesignModel.h"
#include "kinduction/SatEncoding.h"
#include "proof/SignalCorrespondence.h"
#include "proof/StateSignalCorrespondence.h"
#include "proof/TransitionExprResolver.h"

namespace KEPLER_FORMAL::SEC {

namespace {

// One bit per simulation pattern.
using Words = std::unordered_map<size_t, uint64_t>;

uint64_t evaluateWords(BoolExpr* root, Words& leaves, std::mt19937_64& random,
                       std::unordered_map<BoolExpr*, uint64_t>& values) {
  std::vector<BoolExpr*> stack{root};
  while (!stack.empty()) {
    BoolExpr* node = stack.back();
    if (values.contains(node)) {
      stack.pop_back();
      continue;
    }
    if (node->getOp() == Op::VAR) {
      // Constants are Var(0) and Var(1). A leaf without a value is an input.
      const size_t id = node->getId();
      values[node] = id == 0 ? 0 : id == 1 ? ~uint64_t{0}
                                           : leaves.try_emplace(id, random()).first->second;
      stack.pop_back();
      continue;
    }
    BoolExpr* left = node->getLeft();
    BoolExpr* right = node->getOp() == Op::NOT ? nullptr : node->getRight();
    const bool leftReady = values.contains(left);
    const bool rightReady = right == nullptr || values.contains(right);
    if (!leftReady || !rightReady) {
      if (!leftReady) stack.push_back(left);
      if (!rightReady) stack.push_back(right);
      continue;
    }
    const uint64_t a = values.at(left);
    const uint64_t b = right == nullptr ? 0 : values.at(right);
    values[node] = node->getOp() == Op::NOT ? ~a : node->getOp() == Op::AND ? a & b
                 : node->getOp() == Op::OR ? a | b : a ^ b;
    stack.pop_back();
  }
  return values.at(root);
}

uint64_t relationWord(const InternalRelationCandidate& candidate, const Words& state,
                      bool allowXEquality) {
  uint64_t holds = ~uint64_t{0};
  for (const auto& [lhs, rhs] : candidate.equalities) {
    holds &= ~(state.at(lhs) ^ state.at(rhs));
  }
  if (!allowXEquality) {
    for (const auto& value : candidate.values) {
      holds &= state.at(value.mayBeOne) ^ state.at(value.mayBeZero);
    }
  }
  return holds;
}

// Rewrites a transition under the hypotheses: a register merged into another
// reads that register's leaf.  The factory is hash-consed, so two transitions
// that are the same formula after the rewrite come back as one node.
//
// A gate with three or more inputs is a chain of two-input nodes, and swapping
// its pins, as physical optimization does, re-brackets that chain.  AND/OR
// chains are therefore rebuilt from their sorted operands, which makes the
// result independent of the pin order: the usual canonical form of structural
// hashing (Kuehlmann, Krohm, DAC 1997).  Wide reduction trees, a 64-bit
// compare for example, are chains of a few hundred operands and pin swaps
// inside them are common, so the bound below only stops pathological chains
// from making the rebuild quadratic.
constexpr size_t kChainOperandLimit = size_t{1} << 16;

BoolExpr* canonicalUnderMerge(BoolExpr* root,
                              const std::unordered_map<size_t, size_t>& merged,
                              std::unordered_map<BoolExpr*, BoolExpr*>& canonical) {
  std::vector<BoolExpr*> chain;
  std::vector<BoolExpr*> operands;
  std::vector<BoolExpr*> stack{root};
  while (!stack.empty()) {
    BoolExpr* node = stack.back();
    if (node == nullptr || canonical.contains(node)) {
      stack.pop_back();
      continue;
    }
    if (node->getOp() == Op::VAR) {
      const auto it = merged.find(node->getId());
      canonical[node] = it == merged.end() || it->second == node->getId()
                            ? node : BoolExpr::Var(it->second);
      stack.pop_back();
      continue;
    }
    BoolExpr* left = node->getLeft();
    BoolExpr* right = node->getOp() == Op::NOT ? nullptr : node->getRight();
    const bool leftReady = canonical.contains(left);
    const bool rightReady = right == nullptr || canonical.contains(right);
    if (!leftReady || !rightReady) {
      if (!leftReady) stack.push_back(left);
      if (!rightReady) stack.push_back(right);
      continue;
    }
    BoolExpr* a = canonical.at(left);
    BoolExpr* b = right == nullptr ? nullptr : canonical.at(right);
    const Op op = node->getOp();
    if (op == Op::NOT || op == Op::XOR) {
      canonical[node] = op == Op::NOT ? BoolExpr::Not(a) : BoolExpr::Xor(a, b);
      stack.pop_back();
      continue;
    }
    operands.clear();
    chain.assign({a, b});
    while (!chain.empty() && operands.size() <= kChainOperandLimit) {
      BoolExpr* term = chain.back();
      chain.pop_back();
      if (term->getOp() == op) {
        chain.push_back(term->getLeft());
        chain.push_back(term->getRight());
      } else {
        operands.push_back(term);
      }
    }
    if (operands.size() > kChainOperandLimit) {
      operands.assign({a, b});
    }
    std::sort(operands.begin(), operands.end(),
              [](const BoolExpr* lhs, const BoolExpr* rhs) { return *lhs < *rhs; });
    operands.erase(std::unique(operands.begin(), operands.end()), operands.end());
    BoolExpr* rebuilt = operands.front();
    for (size_t i = 1; i < operands.size(); ++i) {
      rebuilt = op == Op::AND ? BoolExpr::And(rebuilt, operands[i])
                              : BoolExpr::Or(rebuilt, operands[i]);
    }
    canonical[node] = rebuilt;
    stack.pop_back();
  }
  return root == nullptr ? nullptr : canonical.at(root);
}

// Numbers the same rewrite instead of building it: two transitions get one
// number exactly when they are the same formula after the rewrite.  The
// expression factory never frees a node, so building the rewrite of a whole
// design there keeps a second copy of its logic for the rest of the run.  This
// table lives in a few flat arrays that go back to the system with it.
class RewriteTable {
 public:
  explicit RewriteTable(const std::unordered_map<size_t, size_t>& merged)
      : merged_(merged), nodes_(1), slots_(size_t{1} << 16), memo_(size_t{1} << 16) {}

  // Zero means no expression.
  uint32_t numberOf(BoolExpr* root) {
    if (root == nullptr) {
      return 0;
    }
    stack_.assign({root});
    while (!stack_.empty()) {
      BoolExpr* node = stack_.back();
      if (recall(node) != 0) {
        stack_.pop_back();
        continue;
      }
      const Op op = node->getOp();
      if (op == Op::VAR) {
        const auto it = merged_.find(node->getId());
        remember(node, intern({it == merged_.end() ? node->getId() : it->second, 0, op}));
        stack_.pop_back();
        continue;
      }
      BoolExpr* left = node->getLeft();
      BoolExpr* right = op == Op::NOT ? nullptr : node->getRight();
      if (left == nullptr || (op != Op::NOT && right == nullptr)) {
        // Not a formula this table reads: equal only to itself.
        remember(node, intern({reinterpret_cast<uintptr_t>(node), 0, Op::NONE}));
        stack_.pop_back();
        continue;
      }
      const uint32_t a = recall(left);
      const uint32_t b = right == nullptr ? 0 : recall(right);
      if (a == 0 || (right != nullptr && b == 0)) {
        if (a == 0) stack_.push_back(left);
        if (right != nullptr && b == 0) stack_.push_back(right);
        continue;
      }
      remember(node, op == Op::NOT ? negate(a) : op == Op::XOR
                   ? intern({std::min(a, b), std::max(a, b), op}) : chain(op, a, b));
      stack_.pop_back();
    }
    return recall(root);
  }

 private:
  // `a` is a symbol for a leaf and a node number otherwise.
  struct Node {
    uint64_t a = 0;
    uint32_t b = 0;
    Op op = Op::NONE;
    bool operator==(const Node&) const = default;
  };
  struct Memo {
    BoolExpr* expr = nullptr;
    uint32_t number = 0;
  };

  static size_t mix(uint64_t value) {
    value ^= value >> 33;
    value *= 0xFF51AFD7ED558CCDULL;
    return value ^ (value >> 33);
  }

  uint32_t intern(const Node& node) {
    if (nodes_.size() * 2 > slots_.size()) {
      slots_.assign(slots_.size() * 2, 0);
      for (uint32_t number = 1; number < nodes_.size(); ++number) {
        slots_[freeSlot(nodes_[number])] = number;
      }
    }
    const size_t slot = freeSlot(node);
    if (slots_[slot] == 0) {
      slots_[slot] = static_cast<uint32_t>(nodes_.size());
      nodes_.push_back(node);
    }
    return slots_[slot];
  }

  // The slot holding `node`, or the empty one where it belongs.
  size_t freeSlot(const Node& node) const {
    size_t slot = mix(node.a * 0x9E3779B97F4A7C15ULL + node.b * 31 + static_cast<uint64_t>(node.op));
    for (slot &= slots_.size() - 1; slots_[slot] != 0 && !(nodes_[slots_[slot]] == node);
         slot = (slot + 1) & (slots_.size() - 1)) {
    }
    return slot;
  }

  uint32_t negate(uint32_t a) {
    return nodes_[a].op == Op::NOT ? static_cast<uint32_t>(nodes_[a].a) : intern({a, 0, Op::NOT});
  }

  // See canonicalUnderMerge for the chain rule.
  uint32_t chain(Op op, uint32_t a, uint32_t b) {
    operands_.clear();
    chain_.assign({a, b});
    while (!chain_.empty() && operands_.size() <= kChainOperandLimit) {
      const uint32_t term = chain_.back();
      chain_.pop_back();
      if (nodes_[term].op == op) {
        chain_.push_back(static_cast<uint32_t>(nodes_[term].a));
        chain_.push_back(nodes_[term].b);
      } else {
        operands_.push_back(term);
      }
    }
    if (operands_.size() > kChainOperandLimit) {
      operands_.assign({a, b});
    }
    std::sort(operands_.begin(), operands_.end());
    operands_.erase(std::unique(operands_.begin(), operands_.end()), operands_.end());
    uint32_t rebuilt = operands_.front();
    for (size_t i = 1; i < operands_.size(); ++i) {
      rebuilt = intern({rebuilt, operands_[i], op});
    }
    return rebuilt;
  }

  size_t memoSlot(BoolExpr* expr) const {
    size_t slot = mix(reinterpret_cast<uintptr_t>(expr)) & (memo_.size() - 1);
    while (memo_[slot].expr != nullptr && memo_[slot].expr != expr) {
      slot = (slot + 1) & (memo_.size() - 1);
    }
    return slot;
  }

  uint32_t recall(BoolExpr* expr) const { return memo_[memoSlot(expr)].number; }

  void remember(BoolExpr* expr, uint32_t number) {
    if (++memoSize_ * 4 > memo_.size() * 3) {
      std::vector<Memo> old(memo_.size() * 2);
      old.swap(memo_);
      for (const Memo& entry : old) {
        if (entry.expr != nullptr) {
          memo_[memoSlot(entry.expr)] = entry;
        }
      }
    }
    memo_[memoSlot(expr)] = {expr, number};
  }

  const std::unordered_map<size_t, size_t>& merged_;
  std::vector<Node> nodes_;
  std::vector<uint32_t> slots_;
  std::vector<Memo> memo_;
  size_t memoSize_ = 0;
  std::vector<BoolExpr*> stack_;
  std::vector<uint32_t> chain_;
  std::vector<uint32_t> operands_;
};

// Refines every candidate from one counterexample by replaying it, next to
// random states that also satisfy the hypotheses, for several steps (Mony,
// Baumgartner, Paruthi and Kanzelman, "Exploiting Suspected Redundancy
// without Proving It", DAC 2005, section 2: the trace is replayed on the
// original design, with random values where it leaves them open, and
// extended). Pairs of the greatest inductive subset stay
// equal along any such trajectory, so a pair seen differing is outside it.
// This only drops candidates: the certificate remains the SAT proof.
void refuteBySimulation(const KInductionProblem& problem,
                        const TransitionExprResolver& transitions,
                        const std::vector<const InternalRelationCandidate*>& active,
                        const InternalRelationOptions& options,
                        const std::unordered_map<size_t, size_t>& merged,
                        const std::unordered_map<size_t, bool>& counterexample,
                        std::mt19937_64& random,
                        std::vector<char>& refuted) {
  const bool allowX = options.allowXEqualityInInternalRelations;
  Words state;
  for (size_t symbol : problem.allSymbols) {
    state[symbol] = random();
  }
  for (const auto& value : problem.dualRailStatePairs) {
    // Rails 00 are not a value. Only X/X relations need X states.
    state[value.mayBeZero] = ~state[value.mayBeOne] |
        (allowX ? random() & random() & random() : 0);
  }
  for (const auto& [symbol, bit] : counterexample) {
    state[symbol] = (state[symbol] & ~uint64_t{1}) | (bit ? 1 : 0);
  }
  for (size_t symbol : problem.allSymbols) {
    state[symbol] = state.at(merged.at(symbol));
  }
  uint64_t valid = ~uint64_t{0};
  for (const auto* candidate : active) {
    valid &= relationWord(*candidate, state, allowX);
  }
  std::vector<size_t> stateSymbols = problem.state0Symbols;
  stateSymbols.insert(stateSymbols.end(), problem.state1Symbols.begin(),
                      problem.state1Symbols.end());
  stateSymbols.insert(stateSymbols.end(), problem.auxiliaryStateSymbols.begin(),
                      problem.auxiliaryStateSymbols.end());
  // Both tables are kept from step to step: on a large design a new one per
  // step leaves holes in the heap that add up to gigabytes.
  std::unordered_map<BoolExpr*, uint64_t> values;
  Words next;
  for (size_t step = 0; step < 16 && valid != 0; ++step) {
    values.clear();
    next.clear();
    for (size_t symbol : stateSymbols) {
      next[symbol] = state.at(symbol);
    }
    for (const auto* candidate : active) {
      for (const auto& [lhs, rhs] : candidate->equalities) {
        for (size_t symbol : {lhs, rhs}) {
          next[symbol] = evaluateWords(transitions.at(symbol), state, random, values);
        }
      }
    }
    for (const auto& value : problem.dualRailStatePairs) {
      valid &= next.at(value.mayBeOne) | next.at(value.mayBeZero);
    }
    bool progress = false;
    for (size_t i = 0; i < active.size(); ++i) {
      if (!refuted[i] && (~relationWord(*active[i], next, allowX) & valid) != 0) {
        refuted[i] = 1;
        progress = true;
      }
    }
    if (!progress) {
      break;
    }
    state.swap(next);
  }
}

// A binary obligation is the combinational equivalence of the design under
// the hypotheses, the query a LEC solves with no limit; it is allowed a
// hundred times the budget of a rail check.
constexpr uint64_t kBinaryBudgetScale = 100;

// The binary functions of both designs over the proof symbols: a register
// by its may-be-one rail, an input by its shared symbol. The lazy store
// keeps every next-state function before dual-rail lifting; lifted, the two
// rails of one register are two unrelated copies of its logic to a solver.
//
// A register of `complemented` (may-be-one rails) is read through an inverter
// and stands by its may-be-zero rail, the value it was loaded with: a flop
// that stores the complement of its data then compares with the register it
// implements. This is the polarity normalization of van Eijk, "Sequential
// Equivalence Checking Based on Structural Similarities", TCAD 2000, section
// III, done with the inverter pair that Mishchenko, Case, Brayton and Jang,
// "Scalable and Scalably-Verifiable Sequential Synthesis", ICCAD 2008,
// section 3.1, put on a register and move over it.
class BinaryFormulas {
 public:
  explicit BinaryFormulas(const LazyTransitionStore& store,
                          const std::unordered_set<size_t>& complemented = {})
      : store_(store), complemented_(complemented) {
    for (size_t design = 0; design < 2; ++design) {
      symbolMap_[design] = store.localToCombinedByDesign[design];
      for (const auto& [local, rails] :
           store.dualRailStateByLocalSymbolByDesign[design]) {
        if (!complemented.contains(rails.mayBeOne)) {
          symbolMap_[design][local] = rails.mayBeOne;
          continue;
        }
        symbolMap_[design][local] = rails.mayBeZero;
        inverted_.emplace(rails.mayBeZero, BoolExpr::Not(BoolExpr::Var(rails.mayBeZero)));
      }
    }
  }

  bool isRailOne(size_t symbol) const {
    const auto it = store_.sourceByStateSymbol.find(symbol);
    return it != store_.sourceByStateSymbol.end() &&
           it->second.rail == LazyTransitionRail::DualRailOne;
  }

  // Whether these functions read a register by this symbol.
  bool reads(size_t symbol) const {
    return inverted_.contains(symbol) || (isRailOne(symbol) && !complemented_.contains(symbol));
  }

  BoolExpr* remap(size_t design, BoolExpr* local) {
    return substituteBoolExprVariableExpressions(
        remapBoolExprVariables(local, symbolMap_[design], memo_[design]), inverted_,
        invertedMemo_);
  }

  BoolExpr* transition(size_t symbol) {
    auto& expr = transitionBySymbol_[symbol];
    if (expr == nullptr) {
      const auto& source = store_.sourceByStateSymbol.at(symbol);
      expr = remap(source.designIndex, source.localExpr);
      if (inverted_.contains(symbol)) {
        expr = BoolExpr::Not(expr);
      }
    }
    return expr;
  }

 private:
  const LazyTransitionStore& store_;
  const std::unordered_set<size_t> complemented_;
  std::unordered_map<size_t, BoolExpr*> inverted_;
  std::array<std::unordered_map<size_t, size_t>, 2> symbolMap_;
  std::array<std::unordered_map<BoolExpr*, BoolExpr*>, 2> memo_;
  std::unordered_map<BoolExpr*, BoolExpr*> invertedMemo_;
  std::unordered_map<size_t, BoolExpr*> transitionBySymbol_;
};
// The refinement of refuteBySimulation on the 0/1 functions (Mony,
// Baumgartner, Paruthi and Kanzelman, "Exploiting Suspected Redundancy
// without Proving It", DAC 2005, section 2): each candidate is the one pair
// of symbols its two registers are read by, and there are no rails. Without
// it a round drops only the pairs one counterexample happens to tell apart,
// and every round proves the whole design again.
void refuteBinaryBySimulation(const KInductionProblem& problem,
                              BinaryFormulas& binary,
                              const std::vector<std::pair<size_t, size_t>>& pairs,
                              const std::unordered_map<size_t, size_t>& merged,
                              const std::unordered_map<size_t, bool>& counterexample,
                              std::mt19937_64& random,
                              std::vector<char>& refuted) {
  Words state;
  for (size_t symbol : problem.allSymbols) {
    state[symbol] = random();
  }
  for (const auto& [symbol, bit] : counterexample) {
    state[symbol] = (state[symbol] & ~uint64_t{1}) | (bit ? 1 : 0);
  }
  for (size_t symbol : problem.allSymbols) {
    state[symbol] = state.at(merged.at(symbol));
  }
  uint64_t valid = ~uint64_t{0};
  for (const auto& [lhs, rhs] : pairs) {
    valid &= ~(state.at(lhs) ^ state.at(rhs));
  }
  // Both tables are kept from step to step, as above.
  std::unordered_map<BoolExpr*, uint64_t> values;
  Words next;
  for (size_t step = 0; step < 16 && valid != 0; ++step) {
    values.clear();
    // A register outside every pair keeps its value; inputs are drawn anew.
    next.clear();
    for (const auto* symbols : {&problem.state0Symbols, &problem.state1Symbols,
                                &problem.auxiliaryStateSymbols}) {
      for (size_t symbol : *symbols) {
        next[symbol] = state.at(symbol);
      }
    }
    for (const auto& [lhs, rhs] : pairs) {
      for (size_t symbol : {lhs, rhs}) {
        next[symbol] = evaluateWords(binary.transition(symbol), state, random, values);
      }
    }
    bool progress = false;
    for (size_t i = 0; i < pairs.size(); ++i) {
      if (!refuted[i] && ((next.at(pairs[i].first) ^ next.at(pairs[i].second)) & valid) != 0) {
        refuted[i] = 1;
        progress = true;
      }
    }
    if (!progress) {
      break;
    }
    state.swap(next);
  }
}

// The binary function of every observed output in each design; null where a
// design has none under the output's name.
std::vector<std::pair<BoolExpr*, BoolExpr*>> binaryOutputFunctions(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    BinaryFormulas& binary,
    const KInductionProblem& problem) {
  const std::array<const SequentialDesignModel*, 2> models{&model0, &model1};
  std::array<std::unordered_map<std::string, SignalKey>, 2> keyByName;
  for (size_t design = 0; design < 2; ++design) {
    for (const auto& key : models[design]->allObservedOutputs) {
      if (const auto name = models[design]->displayNameByKey.find(key);
          name != models[design]->displayNameByKey.end()) {
        keyByName[design].emplace(name->second, key);
      }
    }
  }
  const size_t count = std::min(problem.observedOutputNames.size(),
                                problem.observedOutputExprs0.size());
  std::vector<std::pair<BoolExpr*, BoolExpr*>> functions(count, {nullptr, nullptr});
  for (size_t i = 0; i < count; ++i) {
    std::array<BoolExpr*, 2> function{nullptr, nullptr};
    for (size_t design = 0; design < 2; ++design) {
      const auto key = keyByName[design].find(problem.observedOutputNames[i]);
      if (key == keyByName[design].end()) {
        break;
      }
      const auto expr = models[design]->observedOutputExprByKey.find(key->second);
      if (expr == models[design]->observedOutputExprByKey.end()) {
        break;
      }
      function[design] = binary.remap(design, expr->second);
    }
    functions[i] = {function[0], function[1]};
  }
  return functions;
}

// What signal correspondence reads on the binary functions: every register
// by its may-be-one rail, the outputs, and the candidate pairs as the
// registers that share their unknown boot value.
BinarySignalCorrespondenceInput binarySignalCorrespondenceInput(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const std::vector<InternalRelationCandidate>& candidates,
    const KInductionProblem& problem) {
  BinaryFormulas binary(*problem.lazyTransitions);
  BinarySignalCorrespondenceInput input;
  for (const auto& [symbol, source] : problem.lazyTransitions->sourceByStateSymbol) {
    if (source.rail == LazyTransitionRail::DualRailOne) {
      input.transitions.emplace_back(symbol, binary.transition(symbol));
    }
  }
  // The store is a hash map; the machine is built in symbol order.
  std::sort(input.transitions.begin(), input.transitions.end(),
            [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });
  input.outputs = binaryOutputFunctions(model0, model1, binary, problem);
  for (const auto& candidate : candidates) {
    for (const auto& [lhs, rhs] : candidate.equalities) {
      if (binary.isRailOne(lhs) && binary.isRailOne(rhs)) {
        input.commonStart.emplace_back(lhs, rhs);
      }
    }
  }
  return input;
}

// Discharges the outputs marked as proved like structurally identical ones, see
// dischargeStructurallyEquivalentOutputs. Returns their number.
size_t dischargeProvedOutputs(const std::vector<char>& proved, KInductionProblem& problem) {
  if (problem.structurallyProvedOutputs.size() != problem.observedOutputExprs0.size()) {
    problem.structurallyProvedOutputs.assign(problem.observedOutputExprs0.size(), false);
  }
  size_t dischargedCount = 0;
  for (size_t i = 0; i < proved.size(); ++i) {
    if (!proved[i]) {
      continue;
    }
    ++dischargedCount;
    problem.observedOutputExprs0[i] = BoolExpr::createTrue();
    problem.observedOutputExprs1[i] = BoolExpr::createTrue();
    if (i < problem.dualRailOutputStrictEqualityExprs.size()) {
      problem.dualRailOutputStrictEqualityExprs[i] = BoolExpr::createTrue();
    }
    problem.structurallyProvedOutputs[i] = true;
  }
  if (dischargedCount > 0) {
    BoolExpr* property = BoolExpr::createTrue();
    for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
      property = BoolExpr::And(
          property,
          makeEqualityExpr(problem.observedOutputExprs0[i], problem.observedOutputExprs1[i]));
    }
    problem.property = BoolExpr::simplify(property);
    problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
    problem.inductionProperty = problem.property;
    problem.inductionBad = problem.bad;
  }
  return dischargedCount;
}

// Outputs whose two functions agree in binary semantics over the merged
// registers are one Boolean function, so their exact ternary values agree
// as well; the rail obligation of such an output is discharged.
size_t dischargeBinaryEqualOutputs(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const std::vector<std::pair<size_t, size_t>>& proved,
    BinaryFormulas& binary,
    Config::SolverType solverType,
    KInductionProblem& problem) {
  std::unordered_map<size_t, size_t> merged;
  const auto representative = [&merged](size_t symbol) {
    for (auto it = merged.find(symbol); it != merged.end(); it = merged.find(symbol)) {
      symbol = it->second;
    }
    return symbol;
  };
  for (const auto& [lhs, rhs] : proved) {
    const size_t a = representative(lhs);
    const size_t b = representative(rhs);
    if (a != b) {
      merged[std::max(a, b)] = std::min(a, b);
    }
  }
  for (auto& [_, target] : merged) {
    target = representative(target);
  }
  const auto unmerged = binaryOutputFunctions(model0, model1, binary, problem);
  const size_t count = unmerged.size();
  std::vector<char> discharged(count, 0);
  std::vector<size_t> pending;
  std::vector<std::pair<BoolExpr*, BoolExpr*>> functions(count);
  std::unordered_map<BoolExpr*, BoolExpr*> canonical;
  for (size_t i = 0; i < count; ++i) {
    if (unmerged[i].first == nullptr || unmerged[i].second == nullptr) {
      continue;
    }
    const std::array<BoolExpr*, 2> function{
        canonicalUnderMerge(unmerged[i].first, merged, canonical),
        canonicalUnderMerge(unmerged[i].second, merged, canonical)};
    if (function[0] == function[1]) {
      discharged[i] = 1;
      continue;
    }
    functions[i] = {function[0], function[1]};
    pending.push_back(i);
  }
  if (!pending.empty()) {
    SATSolverWrapper::CadicalWorkBudget budget(
        100000 * kBinaryBudgetScale, 10000000 * kBinaryBudgetScale,
        100000000 * kBinaryBudgetScale);
    SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
    SATSolverWrapper solver(SATSolverWrapper::assumptionSolverTypeFor(solverType));
    // The functions already read the representative registers.
    FrameFormulaEncoder current(solver, {}, true, 0);
    std::vector<int> differences;
    std::vector<int> badClause;
    for (size_t i : pending) {
      differences.push_back(current.encode(
          BoolExpr::Xor(functions[i].first, functions[i].second)));
      badClause.push_back(differences.back());
    }
    const int anyDifference = solver.newVar() + 2;
    badClause.push_back(-anyDifference);
    solver.addClause(badClause);
    const auto status = solver.solveWithAssumptionsStatus(
        {anyDifference}, 10000 * kBinaryBudgetScale, 1000000 * kBinaryBudgetScale,
        10000000 * kBinaryBudgetScale);
    for (size_t j = 0; j < pending.size(); ++j) {
      discharged[pending[j]] =
          status == SATSolverWrapper::SolveStatus::Unsat ||
          solver.solveWithAssumptionsStatus({differences[j]}, 10000, 1000000, 10000000) ==
              SATSolverWrapper::SolveStatus::Unsat;
    }
  }
  return dischargeProvedOutputs(discharged, problem);
}

// The open output ports that are not one function in 0/1: one design reads a
// value that is unknown for good where the other has logic. Each is proved by
// itself, on the three-valued values of both designs.
//
// Three-valued evaluation is monotonic: replacing an unknown by a known value
// keeps every value that was known (Brand, Bergamaschi and Stok, "Be Careful
// with Don't Cares", ICCAD 1995, Definition 5 and Theorem 1), and a difference
// is a 0 against a 1 only (Scholl and Becker, "Checking Equivalence for
// Partial Implementations", DAC 2001, section 2.1). So an output without a
// difference on a state where unknown registers hold known values has none
// on the state itself. The registers so replaced are those of `certified`,
// the pairs proved equal in 0/1: the two registers of a pair hold one known
// value. The pairs never load opposite known values, which is what their
// proof says, so every state has such a replacement.
//
// One induction step per output over the replaced states: the output has no
// difference in the start state, whatever known values the pairs take there,
// and from a state without a difference every next state has none. A next
// state gives each pair any known value that both its registers can load;
// every other register loads what its logic gives. A register that holds its
// value keeps the one it starts with, unknown for an X or Z constant.
size_t proveOutputsOverKnownPairs(
    const std::vector<std::pair<size_t, size_t>>& certified,
    const BinaryFormulas& binary,
    Config::SolverType solverType,
    KInductionProblem& problem) {
  const std::unordered_map<size_t, bool> initial(
      problem.initialStateAssignments.begin(), problem.initialStateAssignments.end());
  const TransitionExprResolver transitions(problem);
  std::unordered_map<size_t, size_t> otherRail;
  for (const auto& rails : problem.dualRailStatePairs) {
    otherRail.emplace(rails.mayBeOne, rails.mayBeZero);
    otherRail.emplace(rails.mayBeZero, rails.mayBeOne);
  }
  // The classes of registers certified equal, each register by the symbol
  // the binary functions read it by.
  std::map<size_t, size_t> parent;
  const auto root = [&parent](size_t symbol) {
    for (auto it = parent.find(symbol); it != parent.end() && it->second != symbol;
         it = parent.find(symbol)) {
      symbol = it->second;
    }
    return symbol;
  };
  for (const auto& [lhs, rhs] : certified) {
    if (binary.reads(lhs) && binary.reads(rhs) && otherRail.contains(lhs) &&
        otherRail.contains(rhs)) {
      const size_t a = root(lhs);
      const size_t b = root(rhs);
      parent[std::min(a, b)] = std::min(a, b);
      parent[std::max(a, b)] = std::min(a, b);
    }
  }
  std::map<size_t, size_t> indexOfRoot;
  std::vector<std::vector<size_t>> classes;
  std::unordered_map<size_t, size_t> classOf;
  for (const auto& [symbol, _] : parent) {
    const size_t index = indexOfRoot.try_emplace(root(symbol), classes.size()).first->second;
    if (index == classes.size()) {
      classes.emplace_back();
    }
    classes[index].push_back(symbol);
    classOf.emplace(symbol, index);
    classOf.emplace(otherRail.at(symbol), index);
  }
  if (classes.empty()) {
    return 0;
  }

  SATSolverWrapper::CadicalWorkBudget budget(
      100000 * kBinaryBudgetScale, 10000000 * kBinaryBudgetScale,
      100000000 * kBinaryBudgetScale);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  SATSolverWrapper solver(SATSolverWrapper::assumptionSolverTypeFor(solverType));
  // A frame gives each class one known value: a literal for the rail its
  // symbols stand for, and one for the other rail, never both.
  struct Known {
    int value = 0;
    int other = 0;
  };
  const auto knownClasses = [&](std::unordered_map<size_t, int>& leaves) {
    std::vector<Known> known;
    for (const auto& symbols : classes) {
      known.push_back({solver.newVar() + 2, solver.newVar() + 2});
      solver.addClause({known.back().value, known.back().other});
      solver.addClause({-known.back().value, -known.back().other});
      for (size_t symbol : symbols) {
        leaves.emplace(symbol, known.back().value);
        leaves.emplace(otherRail.at(symbol), known.back().other);
      }
    }
    return known;
  };
  std::array<std::unordered_map<size_t, int>, 3> leaves;
  const auto knownAtStart = knownClasses(leaves[0]);
  knownClasses(leaves[1]);
  const auto knownNext = knownClasses(leaves[2]);
  FrameFormulaEncoder start(solver, std::move(leaves[0]), true, 0);
  FrameFormulaEncoder current(solver, std::move(leaves[1]), true, 0);
  FrameFormulaEncoder next(solver, std::move(leaves[2]), true, 0);
  // The known value of a class in the start state is one its registers start
  // with.
  for (size_t index = 0; index < classes.size(); ++index) {
    bool value = true;
    bool other = true;
    for (size_t symbol : classes[index]) {
      const auto valueStart = initial.find(symbol);
      const auto otherStart = initial.find(otherRail.at(symbol));
      value &= valueStart == initial.end() || valueStart->second;
      other &= otherStart == initial.end() || otherStart->second;
    }
    if (!value && !other) {
      return 0;  // LCOV_EXCL_LINE: certified pairs start alike
    }
    if (!value) {
      solver.addClause({-knownAtStart[index].value});
    }
    if (!other) {
      solver.addClause({-knownAtStart[index].other});
    }
  }

  // The logic of the outputs taken on is bounded: an output whose logic
  // passes the limit, and every one after it, is left to the engine.
  constexpr size_t kLogicNodeLimit = size_t{1} << 21;
  std::unordered_set<BoolExpr*> counted;
  std::vector<BoolExpr*> stack;
  const auto count = [&](BoolExpr* expr) {
    stack.push_back(expr);
    while (!stack.empty()) {
      BoolExpr* node = stack.back();
      stack.pop_back();
      if (node == nullptr || !counted.insert(node).second || node->getOp() == Op::VAR) {
        continue;
      }
      stack.push_back(node->getLeft());
      stack.push_back(node->getOp() == Op::NOT ? nullptr : node->getRight());
    }
  };
  const auto stateSupport = [&](BoolExpr* expr) {
    std::set<size_t> support;
    std::unordered_set<BoolExpr*> seen;
    stack.push_back(expr);
    while (!stack.empty()) {
      BoolExpr* node = stack.back();
      stack.pop_back();
      if (node == nullptr || !seen.insert(node).second) {
        continue;
      }
      if (node->getOp() != Op::VAR) {
        stack.push_back(node->getLeft());
        stack.push_back(node->getOp() == Op::NOT ? nullptr : node->getRight());
      } else if (classOf.contains(node->getId()) || transitions.contains(node->getId())) {
        support.insert(node->getId());
      }
    }
    return support;
  };
  struct Obligation {
    size_t output = 0;
    int atStart = 0;
    int now = 0;
    int then = 0;
  };
  std::vector<Obligation> obligations;
  std::vector<char> nextClass(classes.size(), 0);
  std::unordered_set<size_t> nextRegisters;
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    if (i < problem.structurallyProvedOutputs.size() && problem.structurallyProvedOutputs[i]) {
      continue;
    }
    BoolExpr* property = makeEqualityExpr(problem.observedOutputExprs0[i],
                                          problem.observedOutputExprs1[i]);
    const auto support = stateSupport(property);
    count(property);
    for (size_t symbol : support) {
      const auto known = classOf.find(symbol);
      if (known == classOf.end()) {
        count(transitions.at(symbol));
        continue;
      }
      for (size_t member : classes[known->second]) {
        for (size_t rail : {member, otherRail.at(member)}) {
          if (transitions.contains(rail)) {
            count(transitions.at(rail));
          }
        }
      }
    }
    if (counted.size() > kLogicNodeLimit) {
      break;
    }
    for (size_t symbol : support) {
      const auto known = classOf.find(symbol);
      if (known == classOf.end()) {
        if (nextRegisters.insert(symbol).second) {
          addLiteralEquivalence(solver, next.encode(BoolExpr::Var(symbol)),
                                current.encode(transitions.at(symbol)));
        }
        continue;
      }
      if (nextClass[known->second]) {
        continue;
      }
      nextClass[known->second] = 1;
      // The next value of the class is one every register of it can load.
      for (size_t member : classes[known->second]) {
        if (transitions.contains(member)) {
          solver.addClause({-knownNext[known->second].value,
                            current.encode(transitions.at(member))});
        }
        if (const size_t rail = otherRail.at(member); transitions.contains(rail)) {
          solver.addClause({-knownNext[known->second].other,
                            current.encode(transitions.at(rail))});
        }
      }
    }
    obligations.push_back({i, start.encode(property), current.encode(property),
                           next.encode(property)});
  }
  if (obligations.empty()) {
    return 0;
  }
  // Every other register holds a legal value; in the start state the one it
  // starts with, and that one for good when it only holds its value.
  const auto holdsItself = [&](size_t symbol) {
    if (!transitions.contains(symbol)) {
      return false;
    }
    BoolExpr* own = transitions.at(symbol);
    return own->getOp() == Op::VAR && own->getId() == symbol;
  };
  for (const auto& rails : problem.dualRailStatePairs) {
    if (classOf.contains(rails.mayBeOne)) {
      continue;
    }
    const std::array<size_t, 2> symbols{rails.mayBeOne, rails.mayBeZero};
    const bool startsKnown = initial.contains(symbols[0]) && initial.contains(symbols[1]);
    for (FrameFormulaEncoder* frame : {&start, &current}) {
      if (!frame->leafLits().contains(symbols[0]) && !frame->leafLits().contains(symbols[1])) {
        continue;
      }
      const std::array<int, 2> literals{frame->encode(BoolExpr::Var(symbols[0])),
                                        frame->encode(BoolExpr::Var(symbols[1]))};
      if (startsKnown &&
          (frame == &start || (holdsItself(symbols[0]) && holdsItself(symbols[1])))) {
        for (size_t rail = 0; rail < 2; ++rail) {
          solver.addClause({initial.at(symbols[rail]) ? literals[rail] : -literals[rail]});
        }
      } else {
        solver.addClause({literals[0], literals[1]});
      }
    }
  }
  const auto solve = [&solver](const std::vector<int>& assumptions) {
    return solver.solveWithAssumptionsStatus(
        assumptions, 10000 * kBinaryBudgetScale, 1000000 * kBinaryBudgetScale,
        10000000 * kBinaryBudgetScale);
  };
  // The states described must exist, or every answer below is empty.
  if (solve({}) != SATSolverWrapper::SolveStatus::Sat) {
    return 0;  // LCOV_EXCL_LINE
  }
  std::vector<char> proved(problem.observedOutputExprs0.size(), 0);
  for (const auto& obligation : obligations) {
    proved[obligation.output] =
        solve({obligation.now, -obligation.then}) == SATSolverWrapper::SolveStatus::Unsat &&
        solve({-obligation.atStart}) == SATSolverWrapper::SolveStatus::Unsat;
  }
  if (isSecDiagEnabled()) {
    printf("SEC diag: outputs over known pairs classes=%zu tried=%zu proved=%zu nodes=%zu\n",
           classes.size(), obligations.size(),
           static_cast<size_t>(std::count(proved.begin(), proved.end(), 1)), counted.size());
    fflush(stdout);
  }
  return dischargeProvedOutputs(proved, problem);
}

// What may hold on the rails of registers, as clauses over the rails. On a
// pair of registers it is weaker than their equality: two clauses, each "first
// implies second" or "first or second". On the registers of a state machine it
// is one clause, "one of these rails is set".
struct RailRule {
  size_t pair = 0;
  bool implication = false;
  std::vector<std::vector<size_t>> clauses;
  // Literals of the proof: switches the rule on now; the rule one step later.
  int assumed = 0;
  int next = 0;
};

// What holds on the rails between the two registers of each pair. The pairs
// are guesses, so a wrong one ends without a rule. A pair that is equal in 0/1
// but not on the rails is not merged: in three-valued logic that would exclude
// a register showing X where the other shows a value (Huang, Cheng and Chen,
// ACM TODAES 2001, section 5; Wang et al., ICCAD 2021, section V). It gets
// the strongest rule that is proved: one register is at least as known as
// the other (their covering relation, kept between the latches of two
// designs by Burch and Singhal, ICCAD 1998, section 8), or else the two never
// show opposite known values (the output criteria of Huang, Cheng and Chen,
// Definition 8, and of Khasidashvili and Hanna, ENTCS 2003, section 6.1, on
// the pair). `stateFacts` are clauses over the registers of a state machine
// the two designs encode differently (relations between such state variables:
// van Eijk and Jess, ED&TC 1996; Jiang and Brayton, CAV 2004; Wedler, Stoffel
// and Kunz, ASP-DAC 2004; clauses that cross two designs: Wu and Hsiao, DAC
// 2006; Goel, Hsiao, Ramakrishnan and Zaki, ATS 2010). All are proved
// together by induction from the boot state, with the certified equalities as
// hypotheses (van Eijk, TCAD 2000), and a rule that fails is dropped until
// none fails (for implications and clauses: Bjesse and Claessen, FMCAD 2000;
// Lu and Cheng, HLDVT 2006; Case, Mishchenko and Brayton, IWLS 2006 and
// 2008). Outputs that are equal wherever the proved rules hold are
// discharged. A proof that does not finish changes nothing.
void proveRailRules(
    const std::vector<std::pair<DualRailSymbolPair, DualRailSymbolPair>>& pairs,
    const std::vector<std::vector<size_t>>& stateFacts,
    const std::vector<std::pair<size_t, size_t>>& equalities,
    Config::SolverType solverType,
    bool diagnostics,
    KInductionProblem& problem) {
  const std::unordered_map<size_t, bool> initial(
      problem.initialStateAssignments.begin(), problem.initialStateAssignments.end());
  const TransitionExprResolver transitions(problem);
  // Both registers of a certified equality share one current-frame literal.
  std::unordered_map<size_t, size_t> merged;
  for (size_t symbol : problem.allSymbols) {
    merged.emplace(symbol, symbol);
  }
  const auto find = [&merged](size_t symbol) {
    while (merged.at(symbol) != symbol) {
      symbol = merged.at(symbol);
    }
    return symbol;
  };
  for (const auto* list : {&equalities,
                           &std::as_const(problem.sameFrameStateEqualityPairs0),
                           &std::as_const(problem.sameFrameStateEqualityPairs1)}) {
    for (const auto& [lhs, rhs] : *list) {
      const size_t a = find(lhs);
      const size_t b = find(rhs);
      merged[std::max(a, b)] = std::min(a, b);
    }
  }
  for (auto& [symbol, representative] : merged) {
    representative = find(symbol);
  }
  const auto holds = [](const RailRule& rule, const auto& value) {
    BoolExpr* all = BoolExpr::createTrue();
    for (const auto& clause : rule.clauses) {
      BoolExpr* any = value(clause.front());
      any = rule.implication ? BoolExpr::Not(any) : any;
      for (size_t i = 1; i < clause.size(); ++i) {
        any = BoolExpr::Or(any, value(clause[i]));
      }
      all = BoolExpr::And(all, any);
    }
    return all;
  };
  // The rules that hold at boot, strongest first for each pair.
  std::vector<RailRule> active;
  const auto propose = [&](RailRule rule) {
    for (const auto& clause : rule.clauses) {
      bool base = false;
      for (size_t i = 0; i < clause.size(); ++i) {
        if (!transitions.contains(clause[i]) || !initial.contains(clause[i])) {
          return;
        }
        base |= initial.at(clause[i]) != (rule.implication && i == 0);
      }
      if (!base) {
        return;
      }
    }
    active.push_back(std::move(rule));
  };
  for (size_t i = 0; i < pairs.size(); ++i) {
    const auto& [a, b] = pairs[i];
    // Registers already proved equal need no rule.
    if (merged.contains(a.mayBeOne) && merged.contains(b.mayBeOne) &&
        merged.at(a.mayBeOne) == merged.at(b.mayBeOne)) {
      continue;
    }
    propose({i, true, {{b.mayBeOne, a.mayBeOne}, {b.mayBeZero, a.mayBeZero}}});
    propose({i, true, {{a.mayBeOne, b.mayBeOne}, {a.mayBeZero, b.mayBeZero}}});
    propose({i, false, {{a.mayBeZero, b.mayBeOne}, {a.mayBeOne, b.mayBeZero}}});
  }
  for (const auto& fact : stateFacts) {
    propose({pairs.size(), false, {fact}});
  }
  const size_t proposed = active.size();
  if (proposed == 0) {
    return;
  }
  // One solver serves every round, and one budget all of them: a large design
  // drops its wrong guesses over many rounds.
  SATSolverWrapper::CadicalWorkBudget budget(1000000, 100000000, 1000000000);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  SATSolverWrapper solver(SATSolverWrapper::assumptionSolverTypeFor(solverType));
  FrameFormulaEncoder current(solver, {}, &merged, true, 0);
  for (RailRule& rule : active) {
    rule.assumed = solver.newVar() + 2;
    solver.addClause({-rule.assumed, current.encode(holds(rule, [](size_t symbol) {
                        return BoolExpr::Var(symbol);
                      }))});
    rule.next = current.encode(holds(rule, [&](size_t symbol) { return transitions.at(symbol); }));
  }
  const auto excludeEmptyRailValue = [&]() {
    for (const auto& value : problem.dualRailStatePairs) {
      if (current.leafLits().contains(merged.at(value.mayBeOne)) ||
          current.leafLits().contains(merged.at(value.mayBeZero))) {
        solver.addClause({current.encode(BoolExpr::Var(value.mayBeOne)),
                          current.encode(BoolExpr::Var(value.mayBeZero))});
      }
    }
  };
  excludeEmptyRailValue();
  // Which of the conclusions the active rules do not imply: those a
  // counterexample breaks, or those the solver cannot prove one by one. None
  // means that all of them hold.
  const auto failing = [&](const std::vector<int>& conclusions) {
    const int anyFails = solver.newVar() + 2;
    std::vector<int> badClause{-anyFails};
    for (int conclusion : conclusions) {
      badClause.push_back(-conclusion);
    }
    solver.addClause(badClause);
    std::vector<int> assumptions{anyFails};
    for (const RailRule& rule : active) {
      assumptions.push_back(rule.assumed);
    }
    const auto status =
        solver.solveWithAssumptionsStatus(assumptions, 100000, 10000000, 100000000);
    std::vector<char> fails(conclusions.size(), 0);
    for (size_t i = 0; i < conclusions.size(); ++i) {
      if (status == SATSolverWrapper::SolveStatus::Sat) {
        fails[i] = !solver.getLiteralValue(conclusions[i]);
      } else if (status == SATSolverWrapper::SolveStatus::Unknown) {
        assumptions.front() = -conclusions[i];
        fails[i] = solver.solveWithAssumptionsStatus(assumptions, 1000, 100000, 1000000) !=
                   SATSolverWrapper::SolveStatus::Unsat;
      }
    }
    solver.addClause({-anyFails});
    return fails;
  };
  // A rule is dropped when the next frame can break it, or when the solver
  // cannot tell. The rest is a certificate once a round drops nothing.
  bool certified = false;
  size_t rounds = 0;
  for (; !active.empty() && !certified; ++rounds) {
    std::vector<int> conclusions;
    for (const RailRule& rule : active) {
      conclusions.push_back(rule.next);
    }
    const auto fails = failing(conclusions);
    std::vector<RailRule> kept;
    for (size_t i = 0; i < active.size(); ++i) {
      if (!fails[i]) {
        kept.push_back(std::move(active[i]));
      }
    }
    certified = kept.size() == active.size();
    active = std::move(kept);
  }
  size_t closed = 0;
  if (certified) {
    // The rules hold in every reachable state, so an output that is equal
    // wherever they hold is proved.
    std::vector<char> proved(problem.observedOutputExprs0.size(), 1);
    std::vector<size_t> open;
    std::vector<int> equal;
    for (size_t i = 0; i < proved.size(); ++i) {
      if (i < problem.structurallyProvedOutputs.size() && problem.structurallyProvedOutputs[i]) {
        continue;
      }
      open.push_back(i);
      equal.push_back(current.encode(makeEqualityExpr(problem.observedOutputExprs0[i],
                                                      problem.observedOutputExprs1[i])));
    }
    excludeEmptyRailValue();
    for (bool settled = false; !open.empty() && !settled;) {
      const auto fails = failing(equal);
      size_t kept = 0;
      for (size_t i = 0; i < open.size(); ++i) {
        if (fails[i]) {
          proved[open[i]] = 0;
        } else {
          open[kept] = open[i];
          equal[kept++] = equal[i];
        }
      }
      settled = kept == open.size();
      open.resize(kept);
      equal.resize(kept);
    }
    closed = open.size();
    dischargeProvedOutputs(proved, problem);
    problem.sameFrameStateImplicationPairs.clear();
    problem.sameFrameStateDisjunctionPairs.clear();
  }
  // The compatibility rule follows from a covering rule of the same pair.
  std::unordered_set<size_t> covered;
  for (const RailRule& rule : active) {
    if (!certified || (!rule.implication && covered.contains(rule.pair))) {
      continue;
    }
    if (rule.implication) {
      covered.insert(rule.pair);
    }
    auto& target = rule.implication ? problem.sameFrameStateImplicationPairs
                                    : problem.sameFrameStateDisjunctionPairs;
    for (const auto& clause : rule.clauses) {
      // The engines take clauses of two rails; a longer one has served the
      // outputs above.
      if (clause.size() == 2) {
        target.emplace_back(clause[0], clause[1]);
      }
    }
  }
  if (diagnostics) {
    printf("SEC summary: register_rules pairs=%zu state_facts=%zu proposed=%zu proved=%zu "
           "rounds=%zu ticks=%llu closed_outputs=%zu\n",
           pairs.size(), stateFacts.size(), proposed, certified ? active.size() : 0, rounds,
           static_cast<unsigned long long>(budget.ticksUsed()), closed);
    fflush(stdout);
  }
}

bool hasOpenOutput(const KInductionProblem& problem) {
  return problem.structurallyProvedOutputs.size() < problem.observedOutputExprs0.size() ||
         std::find(problem.structurallyProvedOutputs.begin(),
                   problem.structurallyProvedOutputs.end(), false) !=
             problem.structurallyProvedOutputs.end();
}

// The registers the open outputs read, directly or through other registers, or
// none when their logic is too large for the rules to pay off. Counting stops
// at the limit, so a large design is never built just to be measured.
std::unordered_set<size_t> registersOfOpenOutputs(const KInductionProblem& problem) {
  constexpr size_t kLogicNodeLimit = size_t{1} << 21;
  const TransitionExprResolver transitions(problem);
  std::unordered_set<size_t> registers;
  std::unordered_set<BoolExpr*> seen;
  std::vector<BoolExpr*> stack;
  const auto visit = [&](BoolExpr* node) {
    if (node != nullptr && seen.insert(node).second) {
      stack.push_back(node);
    }
  };
  for (size_t i = 0; i < problem.observedOutputExprs0.size(); ++i) {
    visit(problem.observedOutputExprs0[i]);
    visit(problem.observedOutputExprs1[i]);
  }
  while (!stack.empty()) {
    if (seen.size() > kLogicNodeLimit) {
      return {};
    }
    BoolExpr* node = stack.back();
    stack.pop_back();
    if (node->getOp() != Op::VAR) {
      visit(node->getLeft());
      visit(node->getOp() == Op::NOT ? nullptr : node->getRight());
    } else if (transitions.contains(node->getId()) && registers.insert(node->getId()).second) {
      visit(transitions.at(node->getId()));
    }
  }
  return registers;
}

// A register's name as both designs can have it. Synthesis often names a flop
// after the register it holds, as in `core/state[1]$_DFF_P_`.
std::string registerName(std::string name) {
  name.resize(std::min(name.size(), name.find("$_")));
  std::erase(name, '\\');
  std::replace(name.begin(), name.end(), '/', '.');
  return name;
}

// A bit of a memory by the word and bit of its array, `core/ram[3][0]`, the
// name of the flop a flow builds for it.
constexpr std::string_view kMemoryCell = ".__MEM_CELL";
constexpr std::string_view kMemoryInstance = "_mem/";
std::string memoryBitName(std::string name) {
  if (const auto cell = name.find(kMemoryCell); cell != std::string::npos) {
    std::string array = name.substr(0, cell);
    if (array.ends_with(kMemoryInstance)) {
      array.resize(array.size() - kMemoryInstance.size());
    }
    name = array + name.substr(cell + kMemoryCell.size());
  }
  return name;
}

// The names both designs can have for a register, each with whether the
// register holds the complement of what the name stands for. The net on its
// output names the value there. The instance name of a flop, like the word and
// bit of a memory, names the register it implements, and a flop that stores
// the complement of its data holds the complement of that register.
std::map<std::string, bool> sharedRegisterNames(const SequentialDesignModel& model,
                                               const SignalKey& key) {
  std::map<std::string, bool> names;
  if (auto net = model.outputNetNameByKey.find(key); net != model.outputNetNameByKey.end()) {
    names.emplace(registerName(memoryBitName(net->second)), false);
  }
  if (auto name = model.displayNameByKey.find(key);
      name != model.displayNameByKey.end() &&
      (name->second.find("$_") != std::string::npos ||
       name->second.find(kMemoryCell) != std::string::npos)) {
    names.emplace(registerName(memoryBitName(name->second)),
                  model.complementStoringStates.contains(key));
  }
  names.erase("");
  return names;
}

// Partners for the registers that no name pairs: latch mapping by function
// (Burch and Singhal, "Robust Latch Mapping for Combinational Equivalence
// Checking", ICCAD 1998, sections 3 and 5), after the name-based step as in
// Anastasakis, Damiano, Ma and Stanion, "A Practical and Efficient Method for
// Compare-Point Matching", DAC 2002. The unpaired registers start as one
// class. All registers of a class hold one random value, like the registers
// of a proposed pair; random input vectors then split a class by the
// next-state values of its registers, until none splits. A class left with
// one register of each design is returned. Like a name it is a guess: the
// proof decides.
std::vector<std::pair<size_t, size_t>> partnersByFunction(
    const std::vector<size_t>& unpaired,
    const std::vector<InternalRelationCandidate>& candidates,
    const LazyTransitionStore& store,
    BinaryFormulas& binary) {
  // Registers of a proposed pair read one value.
  std::unordered_map<size_t, size_t> pairClass;
  const auto pairRoot = [&pairClass](size_t symbol) {
    for (auto it = pairClass.find(symbol); it != pairClass.end() && it->second != symbol;
         it = pairClass.find(symbol)) {
      symbol = it->second;
    }
    return symbol;
  };
  for (const auto& candidate : candidates) {
    for (const auto& [lhs, rhs] : candidate.equalities) {
      if (binary.reads(lhs) && binary.reads(rhs)) {
        const size_t a = pairRoot(lhs);
        const size_t b = pairRoot(rhs);
        pairClass[std::min(a, b)] = std::min(a, b);
        pairClass[std::max(a, b)] = std::min(a, b);
      }
    }
  }
  // In symbol order: the values drawn do not depend on the hash table.
  std::vector<std::pair<size_t, size_t>> pairedSymbols;
  for (const auto& [symbol, _] : pairClass) {
    pairedSymbols.emplace_back(symbol, pairRoot(symbol));
  }
  std::sort(pairedSymbols.begin(), pairedSymbols.end());
  std::vector<size_t> classOf(unpaired.size(), 0);
  size_t classes = 1;
  std::mt19937_64 random(1);
  // A round that splits nothing can be bad luck of its vectors; several in a
  // row end the refinement.
  constexpr size_t kQuietRounds = 4;
  constexpr size_t kRoundLimit = 256;
  for (size_t round = 0, quiet = 0; round < kRoundLimit && quiet < kQuietRounds; ++round) {
    Words leaves;
    for (const auto& [symbol, root] : pairedSymbols) {
      leaves[symbol] = leaves.try_emplace(root, random()).first->second;
    }
    std::vector<uint64_t> classWord(classes);
    for (uint64_t& word : classWord) {
      word = random();
    }
    for (size_t i = 0; i < unpaired.size(); ++i) {
      leaves[unpaired[i]] = classWord[classOf[i]];
    }
    std::unordered_map<BoolExpr*, uint64_t> values;
    std::map<std::pair<size_t, uint64_t>, size_t> split;
    std::vector<size_t> next(unpaired.size());
    for (size_t i = 0; i < unpaired.size(); ++i) {
      const uint64_t word = evaluateWords(binary.transition(unpaired[i]), leaves, random, values);
      next[i] = split.try_emplace({classOf[i], word}, split.size()).first->second;
    }
    quiet = split.size() == classes ? quiet + 1 : 0;
    classes = split.size();
    classOf = std::move(next);
  }
  std::vector<std::array<std::vector<size_t>, 2>> members(classes);
  for (size_t i = 0; i < unpaired.size(); ++i) {
    members[classOf[i]][store.sourceByStateSymbol.at(unpaired[i]).designIndex].push_back(
        unpaired[i]);
  }
  std::vector<std::pair<size_t, size_t>> partners;
  for (const auto& sides : members) {
    if (sides[0].size() == 1 && sides[1].size() == 1) {
      partners.emplace_back(sides[0].front(), sides[1].front());
    }
  }
  return partners;
}

// The second try for outputs that are still open: every candidate pair, not
// only those equal in 0/1, and the pairs of registers of one name, also as
// complements. What stays open after that gets the state facts of registers
// that have one name but another number of bits in the two designs.
void proveRulesForOpenOutputs(
    const std::array<const SequentialDesignModel*, 2>& models,
    const std::array<const std::vector<size_t>*, 2>& symbols,
    const std::vector<InternalRelationCandidate>& candidates,
    std::vector<std::pair<DualRailSymbolPair, DualRailSymbolPair>> pairs,
    const std::vector<std::pair<size_t, size_t>>& equalities,
    Config::SolverType solverType,
    bool diagnostics,
    KInductionProblem& problem) {
  const auto registers = registersOfOpenOutputs(problem);
  const auto read = [&registers](const DualRailSymbolPair& rails) {
    return registers.contains(rails.mayBeOne) || registers.contains(rails.mayBeZero);
  };
  const size_t given = pairs.size();
  std::set<std::pair<size_t, size_t>> known;
  for (const auto& [a, b] : pairs) {
    known.insert({a.mayBeOne, b.mayBeOne});
  }
  const auto add = [&](const DualRailSymbolPair& a, const DualRailSymbolPair& b) {
    if (read(a) && read(b) && known.insert({a.mayBeOne, b.mayBeOne}).second) {
      pairs.emplace_back(a, b);
    }
  };
  for (const auto& candidate : candidates) {
    const auto& one = candidate.equalities.front();
    const auto& zero = candidate.equalities.back();
    add({one.first, zero.first}, {one.second, zero.second});
  }
  std::unordered_map<std::string, DualRailSymbolPair> first;
  std::map<std::string, std::array<std::set<size_t>, 2>> vectors;
  for (size_t side = 0; side < models.size(); ++side) {
    const auto& model = *models[side];
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      const DualRailSymbolPair rails{symbols[side]->at(2 * i), symbols[side]->at(2 * i + 1)};
      if (!read(rails)) {
        continue;
      }
      std::set<std::string> names;
      if (auto net = model.outputNetNameByKey.find(model.stateBits[i]);
          net != model.outputNetNameByKey.end()) {
        names.insert(registerName(net->second));
      }
      if (auto name = model.displayNameByKey.find(model.stateBits[i]);
          name != model.displayNameByKey.end() && name->second.find("$_") != std::string::npos) {
        names.insert(registerName(name->second));
      }
      names.erase("");
      for (const std::string& name : names) {
        if (name.back() == ']') {
          vectors[name.substr(0, name.rfind('['))][side].insert({rails.mayBeOne, rails.mayBeZero});
        }
        if (side == 0) {
          first.emplace(name, rails);
        } else if (auto match = first.find(name); match != first.end()) {
          add(match->second, rails);
          add(match->second, {rails.mayBeZero, rails.mayBeOne});
        }
      }
    }
  }
  if (pairs.size() > given) {
    proveRailRules(pairs, {}, equalities, solverType, diagnostics, problem);
  }

  // Every clause of two or three rails over the registers of such a vector,
  // two bits or more in each design. Their number grows with the cube of the
  // bits, and every one costs proof rounds, so the smallest vectors come
  // first and no more than 2000 clauses are tried: a state register is small.
  constexpr size_t kStateFactLimit = 2000;
  std::vector<std::vector<size_t>> machines;
  for (const auto& [name, sides] : vectors) {
    if (sides[0].size() != sides[1].size() && std::min(sides[0].size(), sides[1].size()) >= 4) {
      machines.emplace_back(sides[0].begin(), sides[0].end());
      machines.back().insert(machines.back().end(), sides[1].begin(), sides[1].end());
    }
  }
  std::stable_sort(machines.begin(), machines.end(),
                   [](const auto& a, const auto& b) { return a.size() < b.size(); });
  std::vector<std::vector<size_t>> facts;
  for (const auto& rails : machines) {
    const size_t n = rails.size();
    if (facts.size() + n * (n - 1) / 2 + n * (n - 1) * (n - 2) / 6 > kStateFactLimit) {
      break;
    }
    for (size_t a = 0; a < rails.size(); ++a) {
      for (size_t b = a + 1; b < rails.size(); ++b) {
        facts.push_back({rails[a], rails[b]});
        for (size_t c = b + 1; c < rails.size(); ++c) {
          facts.push_back({rails[a], rails[b], rails[c]});
        }
      }
    }
  }
  if (!facts.empty() && hasOpenOutput(problem)) {
    proveRailRules(pairs, facts, equalities, solverType, diagnostics, problem);
  }
}

}  // namespace

std::vector<std::pair<size_t, size_t>> proveInternalRelations(
    const KInductionProblem& problem,
    const std::vector<InternalRelationCandidate>& candidates,
    const InternalRelationOptions& options,
    Config::SolverType solverType,
    bool commonStartBinary) {
  if (!options.learnInternalRelations || candidates.empty()) {
    return {};
  }
  const std::unordered_map<size_t, bool> initial(
      problem.initialStateAssignments.begin(), problem.initialStateAssignments.end());
  TransitionExprResolver transitions(problem);
  // Binary semantics check the one equality between the symbols the binary
  // functions read the two registers by. Other complement candidates pair
  // unlike rails and are not retried in binary semantics.
  std::optional<BinaryFormulas> binary;
  if (commonStartBinary) {
    if (problem.lazyTransitions == nullptr) {
      return {};
    }
    binary.emplace(*problem.lazyTransitions, problem.complementStoringRegisters);
  }
  const auto transitionOf = [&](size_t symbol) {
    return binary ? binary->transition(symbol) : transitions.at(symbol);
  };
  const auto checked = [&](const InternalRelationCandidate& candidate) {
    const std::span all(candidate.equalities);
    if (!binary) {
      return all;
    }
    for (size_t i = 0; i < all.size(); ++i) {
      if (binary->reads(all[i].first) && binary->reads(all[i].second)) {
        return all.subspan(i, 1);
      }
    }
    return all.first(0);
  };
  std::vector<const InternalRelationCandidate*> active;
  for (const auto& candidate : candidates) {
    bool baseHolds = !checked(candidate).empty();
    for (const auto& [lhs, rhs] : candidate.equalities) {
      baseHolds &= initial.contains(lhs) && initial.contains(rhs) &&
                   initial.at(lhs) == initial.at(rhs) &&
                   transitions.contains(lhs) && transitions.contains(rhs);
    }
    // Binary equality from the common initial state needs no defined values.
    if (!options.allowXEqualityInInternalRelations && !commonStartBinary) {
      for (const auto& value : candidate.values) {
        baseHolds &= initial.contains(value.mayBeOne) &&
                     initial.contains(value.mayBeZero) &&
                     initial.at(value.mayBeOne) != initial.at(value.mayBeZero);
      }
    }
    if (!baseHolds) {
      continue;
    }
    active.push_back(&candidate);
  }

  // Candidates whose two transitions are one formula once the hypotheses merge
  // their registers hold in the next frame wherever the hypotheses hold in the
  // current one; they are proved by that rewrite alone.  Only the rest is
  // solved, and the rest is given up when its logic is too large for the
  // solver to pay off.  Shared logic counts once, and counting stops at the
  // limit, so a large design is never materialized just to be measured.
  constexpr size_t kLogicNodeLimit = size_t{1} << 23;

  // Hypotheses are applied by literal substitution rather than as solver
  // assumptions: encoding both sides' transitions over the same input
  // literals lets CaDiCaL's congruence closure discharge structurally
  // identical logic without search.  Refinement therefore re-encodes in a
  // fresh solver instead of retracting assumptions.
  //
  // A large design is split rather than skipped (Mishchenko et al., ICCAD
  // 2008, section 3.3): every hypothesis is merged in every partition and each
  // candidate is proved in exactly one, so splitting loses no relation.
  constexpr int kPartitionVariables = 1 << 17;
  const auto dropRefuted = [&active](const std::vector<char>& refuted) {
    size_t kept = 0;
    for (size_t i = 0; i < active.size(); ++i) {
      if (!refuted[i]) {
        active[kept++] = active[i];
      }
    }
    active.resize(kept);
  };
  // One generator for all replays, so each one draws new states and inputs:
  // random simulation goes on until it separates nothing more (Mishchenko,
  // Chatterjee, Brayton and Een, "Improvements to Combinational Equivalence
  // Checking", ICCAD 2006, section 3.1).
  std::mt19937_64 random(1);
  for (size_t round = 0; round < 64 && !active.empty(); ++round) {
    const auto roundStart = std::chrono::steady_clock::now();
    std::vector<char> refuted(active.size(), 0);
    // Both registers of a hypothesis share one current-frame literal. A
    // register can be in several hypotheses, so each class of registers they
    // link reads the literal of its first member.
    std::unordered_map<size_t, size_t> merged;
    merged.reserve(problem.allSymbols.size());
    for (size_t symbol : problem.allSymbols) {
      merged.emplace(symbol, symbol);
    }
    const auto classOf = [&merged](size_t symbol) {
      while (merged.at(symbol) != symbol) {
        symbol = merged[symbol] = merged.at(merged.at(symbol));
      }
      return symbol;
    };
    for (const auto* candidate : active) {
      for (const auto& [lhs, rhs] : candidate->equalities) {
        const auto [first, second] = std::minmax({classOf(lhs), classOf(rhs)});
        merged[second] = first;
      }
    }
    for (size_t symbol : problem.allSymbols) {
      merged[symbol] = classOf(symbol);
    }
    std::vector<size_t> pending;
    // The solver reads the rewritten transitions: logic the two registers of a
    // pending candidate have in common is one node there, so it is encoded
    // once and only their real difference is left to search.
    std::unordered_map<size_t, BoolExpr*> rewritten;
    {
      RewriteTable table(merged);
      for (size_t i = 0; i < active.size(); ++i) {
        // Definedness hypotheses are not structural.
        bool structural = options.allowXEqualityInInternalRelations;
        for (const auto& [lhs, rhs] : checked(*active[i])) {
          if (!structural) {
            break;
          }
          const uint32_t left = table.numberOf(transitionOf(lhs));
          structural = left != 0 && left == table.numberOf(transitionOf(rhs));
        }
        if (!structural) {
          pending.push_back(i);
        }
      }
    }
    {
      std::unordered_map<BoolExpr*, BoolExpr*> canonical;
      for (size_t i : pending) {
        for (const auto& [lhs, rhs] : checked(*active[i])) {
          for (size_t symbol : {lhs, rhs}) {
            rewritten[symbol] = canonicalUnderMerge(transitionOf(symbol), merged, canonical);
          }
        }
      }
    }
    const size_t solved = pending.size();
    {
      std::unordered_set<BoolExpr*> counted;
      std::vector<BoolExpr*> stack;
      for (size_t i : pending) {
        for (const auto& [lhs, rhs] : checked(*active[i])) {
          stack.push_back(rewritten.at(lhs));
          stack.push_back(rewritten.at(rhs));
        }
        while (!stack.empty()) {
          BoolExpr* node = stack.back();
          stack.pop_back();
          if (node == nullptr || !counted.insert(node).second) {
            continue;
          }
          stack.push_back(node->getLeft());
          stack.push_back(node->getRight());
        }
        if (counted.size() > kLogicNodeLimit) {
          for (size_t j : pending) {
            refuted[j] = 1;
          }
          pending.clear();
          break;
        }
      }
    }
    for (size_t begin = 0, end = 0; begin < pending.size(); begin = end) {
      // Every limit allows 100 decisions and 1000 ticks for each conflict. A
      // tighter decision or tick limit gives up on queries the conflict limit
      // still allows, and one pair given up unravels every pair that reads it.
      const uint64_t scale = commonStartBinary ? kBinaryBudgetScale : 1;
      SATSolverWrapper::CadicalWorkBudget budget(
          100000 * scale, 10000000 * scale, 100000000 * scale);
      SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
      SATSolverWrapper solver(SATSolverWrapper::assumptionSolverTypeFor(solverType));
      // A partition reads a small part of the design, so solver variables
      // are created on first use rather than for every symbol.
      FrameFormulaEncoder current(solver, {}, &merged, true, 0);
      FrameFormulaEncoder next(solver, {}, true);
      std::set<size_t> targets;
      std::vector<int> conclusions;
      std::vector<int> badClause;
      const int firstVariable = solver.newVar();
      for (; end < pending.size() &&
             (end == begin || solver.newVar() - firstVariable < kPartitionVariables);
           ++end) {
        const auto* candidate = active[pending[end]];
        BoolExpr* relation = BoolExpr::createTrue();
        for (const auto& [lhs, rhs] : checked(*candidate)) {
          for (size_t symbol : {lhs, rhs}) {
            if (targets.insert(symbol).second) {
              addLiteralEquivalence(solver, next.encode(BoolExpr::Var(symbol)),
                                    current.encode(rewritten.at(symbol)));
            }
          }
          relation = BoolExpr::And(relation, BoolExpr::Not(
              BoolExpr::Xor(BoolExpr::Var(lhs), BoolExpr::Var(rhs))));
        }
        if (!options.allowXEqualityInInternalRelations && !commonStartBinary) {
          for (const auto& value : candidate->values) {
            relation = BoolExpr::And(relation, BoolExpr::Xor(
                BoolExpr::Var(value.mayBeOne), BoolExpr::Var(value.mayBeZero)));
          }
        }
        // Equalities are tautological after substitution; definedness
        // hypotheses (when X equality is disallowed) remain real constraints.
        solver.addClause({current.encode(relation)});
        conclusions.push_back(next.encode(relation));
        badClause.push_back(-conclusions.back());
        if (commonStartBinary) {
          continue;
        }
        for (const auto& value : candidate->values) {
          solver.addClause({next.encode(BoolExpr::Var(value.mayBeOne)),
                            next.encode(BoolExpr::Var(value.mayBeZero))});
        }
      }
      for (const auto& value : problem.dualRailStatePairs) {
        if (commonStartBinary) {
          break;
        }
        if (current.leafLits().contains(merged.at(value.mayBeOne)) ||
            current.leafLits().contains(merged.at(value.mayBeZero))) {
          solver.addClause({current.encode(BoolExpr::Var(value.mayBeOne)),
                            current.encode(BoolExpr::Var(value.mayBeZero))});
        }
      }
      const int allTogether = solver.newVar() + 2;
      badClause.push_back(-allTogether);
      solver.addClause(badClause);
      const auto status = solver.solveWithAssumptionsStatus(
          {allTogether}, 10000 * scale, 1000000 * scale, 10000000 * scale);
      if (isSecDiagEnabled()) {
        printf("SEC diag: internal relations round=%zu partition=%zu..%zu vars=%d status=%s "
               "conflicts=%llu decisions=%llu ticks=%llu\n",
               round, begin, end, solver.newVar() - firstVariable,
               status == SATSolverWrapper::SolveStatus::Unsat ? "unsat"
               : status == SATSolverWrapper::SolveStatus::Sat ? "sat" : "unknown",
               static_cast<unsigned long long>(budget.conflictsUsed()),
               static_cast<unsigned long long>(budget.decisionsUsed()),
               static_cast<unsigned long long>(budget.ticksUsed()));
        fflush(stdout);
      }
      if (status == SATSolverWrapper::SolveStatus::Unknown) {
        // Each pair is then its own obligation with its own budget, and only
        // the undecided ones are given up (Mony, Baumgartner, Paruthi and
        // Kanzelman, "Exploiting Suspected Redundancy without Proving It",
        // DAC 2005, section 3: every pair is solved by itself; section 2: a
        // pair that the resource limits leave undecided is discarded).
        // The retries share the unscaled partition budget: the scaled one
        // pays for a single large monolithic query, and a partition can hold
        // tens of thousands of pairs (register files kept as flops), so
        // retries charged to the scaled budget would run for hours.
        SATSolverWrapper::CadicalWorkBudget retryBudget(
            100000, 10000000, 100000000);
        SATSolverWrapper::ScopedCadicalWorkBudget retryScope(retryBudget);
        for (size_t i = begin; i < end; ++i) {
          const auto pairStatus = solver.solveWithAssumptionsStatus(
              {-conclusions[i - begin]}, 1000, 100000, 1000000);
          refuted[pending[i]] = pairStatus != SATSolverWrapper::SolveStatus::Unsat;
          if (refuted[pending[i]] && isSecDiagEnabled() && i - begin < 3) {
            printf("SEC diag: internal relation given up (%s): %s\n",
                   pairStatus == SATSolverWrapper::SolveStatus::Sat ? "sat" : "unknown",
                   active[pending[i]]->label.c_str());
          }
        }
      } else if (status == SATSolverWrapper::SolveStatus::Sat) {
        // The solver goes on to the next counterexample until the pairs that
        // are left hold (Mishchenko et al., ICCAD 2006, section 3.1). One
        // counterexample writes one word of a memory, so a round that stops
        // at the first one never gets through its words. Pairs left undecided
        // here are asked again in the next round.
        size_t answers = 0;
        for (auto latest = status; latest == SATSolverWrapper::SolveStatus::Sat; ++answers) {
          // A replay costs as much as many answers, so it is done periodically
          // (Mishchenko, Chatterjee, Jiang and Brayton, "FRAIGs: A Unifying
          // Representation for Logic Synthesis and Verification", ERL
          // Technical Report, UC Berkeley, 2005, section 5.1).
          if (answers % 64 == 0) {
            std::unordered_map<size_t, bool> counterexample;
            for (const auto& [symbol, literal] : current.leafLits()) {
              counterexample[symbol] = solver.getLiteralValue(literal);
            }
            if (!commonStartBinary) {
              refuteBySimulation(problem, transitions, active, options, merged, counterexample,
                                 random, refuted);
            } else {
              std::vector<std::pair<size_t, size_t>> pairs;
              for (const auto* candidate : active) {
                pairs.push_back(checked(*candidate).front());
              }
              refuteBinaryBySimulation(problem, *binary, pairs, merged, counterexample, random,
                                       refuted);
            }
          }
          std::vector<int> open;
          for (size_t i = begin; i < end; ++i) {
            const bool refutedHere = !solver.getLiteralValue(conclusions[i - begin]);
            refuted[pending[i]] |= refutedHere;
            if (refutedHere && isSecDiagEnabled() && i - begin < 3) {
              printf("SEC diag: internal relation refuted: %s\n",
                     active[pending[i]]->label.c_str());
            }
            if (!refuted[pending[i]]) {
              open.push_back(-conclusions[i - begin]);
            }
          }
          if (open.empty()) {
            break;
          }
          const int anyOpen = solver.newVar() + 2;
          open.push_back(-anyOpen);
          solver.addClause(open);
          latest = solver.solveWithAssumptionsStatus(
              {anyOpen}, 10000 * scale, 1000000 * scale, 10000000 * scale);
        }
        // The replay refutes pairs of later partitions too: they are dropped
        // with this round, so there is nothing left to ask about them.
        pending.erase(std::remove_if(pending.begin() + end, pending.end(),
                                     [&refuted](size_t i) { return refuted[i] != 0; }),
                      pending.end());
      }
    }
    if (isSecDiagEnabled()) {
      printf("SEC diag: internal relations round=%zu active=%zu structural=%zu refuted=%zu "
             "seconds=%.1f\n", round, active.size(), active.size() - solved,
             static_cast<size_t>(std::count(refuted.begin(), refuted.end(), 1)),
             std::chrono::duration<double>(std::chrono::steady_clock::now() - roundStart).count());
      fflush(stdout);
    }
    // The survivors are a certificate only once a whole round refutes nothing:
    // dropping any hypothesis weakens every other partition's proof.
    if (std::find(refuted.begin(), refuted.end(), 1) == refuted.end()) {
      std::set<std::pair<size_t, size_t>> proved;
      for (const auto* candidate : active) {
        proved.insert(candidate->equalities.begin(), candidate->equalities.end());
      }
      return {proved.begin(), proved.end()};
    }
    dropRefuted(refuted);
  }
  // An unfinished fixed point is not a certificate for any surviving guess.
  return {};
}

// What state signal correspondence reads: the 0/1 function of every register
// and output. A flop that holds the complement of the data it loads is read
// through an inverter, and so is the inverted output of a flop with two
// outputs: such a flop is one storage element and an inverter (Raffelsieper,
// "Cell Libraries and Verification", PhD thesis, TU Eindhoven, 2011, section
// 2.3). Both stay registers of their own; only the polarity they are read in
// changes, and the two are named as the outputs of one flop.
StateSignalInput stateSignalInput(const SequentialDesignModel& model0,
                                  const SequentialDesignModel& model1,
                                  const KInductionProblem& problem) {
  const std::array<const SequentialDesignModel*, 2> models{&model0, &model1};
  const std::array<const std::vector<size_t>*, 2> symbols{
      &problem.state0Symbols, &problem.state1Symbols};
  std::unordered_set<size_t> inverted;
  // Per flop with two outputs its design and the state bit of each output.
  std::vector<std::array<size_t, 3>> flops;
  for (size_t side = 0; side < models.size(); ++side) {
    const auto& model = *models[side];
    std::unordered_map<SignalKey, size_t, SignalKeyHash> indexOf;
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      indexOf.emplace(model.stateBits[i], i);
      if (model.complementStoringStates.contains(model.stateBits[i])) {
        inverted.insert(symbols[side]->at(2 * i));
      }
    }
    for (const auto& relation : model.complementedStateRelations) {
      const auto primary = indexOf.find(relation.primaryKey);
      const auto other = indexOf.find(relation.complementedKey);
      if (primary != indexOf.end() && other != indexOf.end() &&
          !model.complementStoringStates.contains(relation.primaryKey)) {
        inverted.insert(symbols[side]->at(2 * other->second));
      }
      if (primary != indexOf.end() && other != indexOf.end()) {
        flops.push_back({side, primary->second, other->second});
      }
    }
  }
  BinaryFormulas binary(*problem.lazyTransitions, inverted);
  StateSignalInput input;
  const auto readSymbol = [&](size_t side, size_t i) {
    const size_t one = symbols[side]->at(2 * i);
    return binary.reads(one) ? one : symbols[side]->at(2 * i + 1);
  };
  for (const auto& [side, output, other] : flops) {
    input.flopOutputs.emplace_back(readSymbol(side, output), readSymbol(side, other));
  }
  for (const auto& [symbol, source] : problem.lazyTransitions->sourceByStateSymbol) {
    if (binary.reads(symbol)) {
      input.transitions.emplace_back(symbol, binary.transition(symbol));
    }
  }
  // The store is a hash map; the machine is built in symbol order.
  std::sort(input.transitions.begin(), input.transitions.end(),
            [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });
  input.outputs = binaryOutputFunctions(model0, model1, binary, problem);
  // The bits of one register by its name, `core/state[1]` and `core/state[0]`.
  for (size_t side = 0; side < models.size(); ++side) {
    const auto& model = *models[side];
    std::map<std::string, std::vector<size_t>> bitsByName;
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      const auto net = model.outputNetNameByKey.find(model.stateBits[i]);
      const auto instance = model.displayNameByKey.find(model.stateBits[i]);
      const std::string name = registerName(
          net != model.outputNetNameByKey.end() && !net->second.empty() ? net->second
          : instance != model.displayNameByKey.end() ? instance->second : std::string());
      const size_t bracket = name.rfind('[');
      if (bracket == std::string::npos || bracket == 0) {
        continue;
      }
      const size_t one = symbols[side]->at(2 * i);
      bitsByName[name.substr(0, bracket)].push_back(binary.reads(one) ? one
                                                                      : symbols[side]->at(2 * i + 1));
    }
    for (auto& [name, bits] : bitsByName) {
      if (bits.size() > 1) {
        input.namedRegisters.push_back(std::move(bits));
      }
    }
  }
  return input;
}

// The registers of the two designs paired by their names, or none unless every
// register of each design has one partner.
static std::vector<InternalRelationCandidate> registersPairedByName(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    const KInductionProblem& problem) {
  std::vector<InternalRelationCandidate> pairs;
  if (model0.stateBits.size() != model1.stateBits.size()) {
    return pairs;
  }
  std::unordered_map<std::string_view, size_t> unpaired;
  for (size_t i = 0; i < model0.stateBits.size(); ++i) {
    const auto name = model0.displayNameByKey.find(model0.stateBits[i]);
    if (name == model0.displayNameByKey.end() || !unpaired.emplace(name->second, i).second) {
      return pairs;
    }
  }
  const auto railsOf = [](const std::vector<size_t>& symbols, size_t i) {
    return DualRailSymbolPair{symbols.at(2 * i), symbols.at(2 * i + 1)};
  };
  for (size_t i = 0; i < model1.stateBits.size(); ++i) {
    const auto name = model1.displayNameByKey.find(model1.stateBits[i]);
    const auto partner =
        name == model1.displayNameByKey.end() ? unpaired.end() : unpaired.find(name->second);
    if (partner == unpaired.end()) {
      return {};
    }
    const auto rails0 = railsOf(problem.state0Symbols, partner->second);
    const auto rails1 = railsOf(problem.state1Symbols, i);
    unpaired.erase(partner);
    pairs.push_back({{{rails0.mayBeOne, rails1.mayBeOne}, {rails0.mayBeZero, rails1.mayBeZero}},
                     {rails0, rails1},
                     isSecDiagEnabled() ? name->second : std::string()});
  }
  return pairs;
}

void learnInternalStateRelations(
    const SequentialDesignModel& model0,
    const SequentialDesignModel& model1,
    KInductionProblem& problem,
    const InternalRelationOptions& options,
    Config::SolverType solverType,
    bool diagnostics) {
  if (!options.learnInternalRelations) {
    return;
  }
  // State signal correspondence comes before the learner. It needs no guess
  // of which registers belong together, and what it proves is proved for good:
  // the relations below are then looked for only when an output is still open.
  // Like the signal correspondence pass further down, it may relate signals
  // that are unknown on both sides, so it is left out when X equality is
  // disallowed.
  if (options.signalCorrespondence && options.stateSignalCorrespondence &&
      options.allowXEqualityInInternalRelations && problem.usesDualRailStateEncoding &&
      problem.lazyTransitions != nullptr) {
    // Two netlists of one flow name their registers alike. Equal registers
    // then often make every output one formula (van Eijk, "Sequential
    // equivalence checking based on structural similarities", IEEE TCAD
    // 19(7), 2000), for a small part of the work of the step.
    if (const auto pairs = registersPairedByName(model0, model1, problem); !pairs.empty()) {
      auto& equalities = problem.sameFrameStateEqualityPairs0;
      const size_t before = equalities.size();
      const auto proved = proveInternalRelations(problem, pairs, options, solverType);
      equalities.insert(equalities.end(), proved.begin(), proved.end());
      dischargeStructurallyEquivalentOutputs(problem, diagnostics);
      if (!hasOpenOutput(problem)) {
        return;
      }
      // The learner below looks for these pairs again, among others.
      equalities.resize(before);
    }
    const auto result = proveStateSignalCorrespondence(
        problem, stateSignalInput(model0, model1, problem), solverType);
    const std::vector<char> provedOutputs(result.provedOutputs.begin(),
                                          result.provedOutputs.end());
    const size_t discharged = dischargeProvedOutputs(provedOutputs, problem);
    if (diagnostics) {
      printf("SEC summary: state_signal_correspondence registers=%zu rounds=%zu "
             "relation_found=%d chosen_start_values=%zu registers_keeping_one=%zu "
             "discharged_outputs=%zu/%zu\n",
             result.registers, result.rounds, result.completed ? 1 : 0,
             result.chosenStartBits, result.heldOneBits, discharged,
             problem.observedOutputExprs0.size());
      fflush(stdout);
    }
    if (!hasOpenOutput(problem)) {
      dischargeStructurallyEquivalentOutputs(problem, diagnostics);
      return;
    }
  }
  const size_t width = problem.usesDualRailStateEncoding ? 2 : 1;
  const std::array<const SequentialDesignModel*, 2> models{&model0, &model1};
  const std::array<const std::vector<size_t>*, 2> symbols{
      &problem.state0Symbols, &problem.state1Symbols};
  using Location = std::pair<size_t, size_t>;
  std::vector<InternalRelationCandidate> candidates;
  // Every relation is proposed once, whichever guess finds it.
  std::set<std::pair<size_t, size_t>> proposed;
  // `swapped` pairs the rails crosswise: in the dual-rail encoding the
  // complement of a value is its rails exchanged (X stays X), so two registers
  // that always hold complementary values are related without any negation.
  // The binary encoding has no such pair; complements are not proposed there.
  auto append = [&](Location lhs, Location rhs, bool swapped) {
    if (swapped && width != 2) {
      return false;  // LCOV_EXCL_LINE: swapped entries exist in dual rail only
    }
    InternalRelationCandidate candidate;
    for (size_t rail = 0; rail < width; ++rail) {
      candidate.equalities.emplace_back(
          symbols[lhs.first]->at(width * lhs.second + rail),
          symbols[rhs.first]->at(width * rhs.second + (swapped ? 1 - rail : rail)));
    }
    if (!proposed.insert(candidate.equalities.front()).second) {
      return false;
    }
    if (width == 2) {
      for (const auto& location : {lhs, rhs}) {
        candidate.values.push_back({
            symbols[location.first]->at(2 * location.second),
            symbols[location.first]->at(2 * location.second + 1)});
      }
    }
    if (isSecDiagEnabled()) {
      for (const auto& location : {lhs, rhs}) {
        const auto& model = *models[location.first];
        const auto name = model.displayNameByKey.find(model.stateBits.at(location.second));
        candidate.label += (candidate.label.empty() ? "" : " ~ ") +
            (name == model.displayNameByKey.end() ? std::string("?") : name->second);
      }
    }
    candidates.push_back(std::move(candidate));
    return true;
  };
  // Names, net names and shared drivers are guesses only. None participates
  // in the certificate: the SAT learner checks the original transitions and
  // boot.  Net names survive flows that re-cluster or rename instances, such
  // as multibit flop clustering, where pin names do not.
  std::unordered_map<std::string, Location> namedStates;
  std::unordered_map<std::string, Location> netNamedStates;
  // One name space for the two designs: each name both can have for a
  // register, with whether its register holds the complement. A flop with an
  // output for the value itself has that state under its name, not the state
  // of its inverted output.
  std::array<std::unordered_map<std::string, std::pair<Location, bool>>, 2> registerNamedStates;
  bool complementByName = false;
  size_t nameCandidates = 0;
  size_t netCandidates = 0;
  size_t driverCandidates = 0;
  for (size_t side = 0; side < models.size(); ++side) {
    const auto& model = *models[side];
    std::unordered_map<BoolExpr*, Location> sharedDrivers;
    for (size_t i = 0; i < model.stateBits.size(); ++i) {
      const auto& key = model.stateBits[i];
      const Location location{side, i};
      if (auto name = model.displayNameByKey.find(key);
          name != model.displayNameByKey.end() && !name->second.empty()) {
        auto [existing, inserted] = namedStates.emplace(name->second, location);
        if (!inserted) {
          nameCandidates += append(existing->second, location, false);
        }
      }
      if (auto net = model.outputNetNameByKey.find(key);
          net != model.outputNetNameByKey.end() && !net->second.empty()) {
        auto [existing, inserted] = netNamedStates.emplace(net->second, location);
        if (!inserted) {
          netCandidates += append(existing->second, location, false);
        }
      }
      for (const auto& [name, complement] : sharedRegisterNames(model, key)) {
        auto [existing, inserted] =
            registerNamedStates[side].emplace(name, std::pair{location, complement});
        if (!inserted && existing->second.second && !complement) {
          existing->second = {location, false};
        }
      }
      auto [driver, inserted] = sharedDrivers.emplace(
          model.nextStateExprByStateKey.at(key), location);
      if (!inserted) {
        driverCandidates += append(driver->second, location, false);
      }
    }
  }
  for (size_t i = 0; i < model1.stateBits.size(); ++i) {
    for (const auto& [name, complement] : sharedRegisterNames(model1, model1.stateBits[i])) {
      const auto other = registerNamedStates[0].find(name);
      if (other != registerNamedStates[0].end() &&
          registerNamedStates[1].at(name).first == Location{1, i}) {
        const bool swapped = other->second.second != complement;
        const bool added = append(other->second.first, Location{1, i}, swapped);
        netCandidates += added;
        complementByName |= added && swapped;
      }
    }
  }
  const bool binaryFunctions = options.binaryRelationRound &&
                               problem.usesDualRailStateEncoding &&
                               problem.lazyTransitions != nullptr;
  size_t functionCandidates = 0;
  if (binaryFunctions) {
    // Where a name pairs a flop with the register it stores the complement
    // of, the binary functions read every such flop through an inverter.
    for (size_t side = 0; complementByName && side < models.size(); ++side) {
      for (size_t i = 0; i < models[side]->stateBits.size(); ++i) {
        if (models[side]->complementStoringStates.contains(models[side]->stateBits[i])) {
          problem.complementStoringRegisters.insert(symbols[side]->at(2 * i));
        }
      }
    }
    BinaryFormulas binary(*problem.lazyTransitions, problem.complementStoringRegisters);
    std::unordered_set<size_t> paired;
    for (const auto& candidate : candidates) {
      for (const auto& [lhs, rhs] : candidate.equalities) {
        paired.insert(lhs);
        paired.insert(rhs);
      }
    }
    std::unordered_map<size_t, Location> locations;
    std::vector<size_t> unpaired;
    for (size_t side = 0; side < models.size(); ++side) {
      for (size_t i = 0; i < models[side]->stateBits.size(); ++i) {
        const size_t one = symbols[side]->at(2 * i);
        if (paired.contains(one)) {
          continue;
        }
        const size_t symbol = binary.reads(one) ? one : symbols[side]->at(2 * i + 1);
        BoolExpr* function = binary.transition(symbol);
        // A register that only holds its value has no function to compare.
        if (function->getOp() != Op::VAR || function->getId() != symbol) {
          locations.emplace(symbol, Location{side, i});
          unpaired.push_back(symbol);
        }
      }
    }
    if (!unpaired.empty()) {
      for (const auto& [lhs, rhs] :
           partnersByFunction(unpaired, candidates, *problem.lazyTransitions, binary)) {
        functionCandidates += append(locations.at(lhs), locations.at(rhs),
                                     binary.isRailOne(lhs) != binary.isRailOne(rhs));
      }
    }
  }
  auto proved = proveInternalRelations(problem, candidates, options, solverType);

  // Propagation to a fixed point (van Eijk, TCAD 2000): a register one stage
  // behind proved pairs has, once those pairs are merged, the same next-state
  // formula as its counterpart, so it is found by rewriting every transition
  // under the proved relations and numbering the result.  Equal numbers
  // propose an equality; in dual rail, numbers equal across the rails propose
  // a complement (the complemented edges of Kuehlmann et al., TCAD 2002).
  // Each round reaches one register stage deeper and re-proves the whole
  // candidate set, so the result stays a jointly inductive certificate.
  constexpr size_t kPropagationRoundLimit = 32;
  // The first round runs with nothing merged: that is the cross-design
  // structural guess, registers whose transitions already read the same
  // inputs.
  size_t propagatedCandidates = 0;
  size_t propagationRounds = 0;
  {
    TransitionExprResolver transitions(problem);
    for (; propagationRounds < kPropagationRoundLimit; ++propagationRounds) {
      std::unordered_map<size_t, size_t> merged;
      merged.reserve(problem.allSymbols.size());
      for (size_t symbol : problem.allSymbols) {
        merged.emplace(symbol, symbol);
      }
      auto representative = [&merged](size_t symbol) {
        while (merged.at(symbol) != symbol) {
          merged[symbol] = merged.at(merged.at(symbol));
          symbol = merged.at(symbol);
        }
        return symbol;
      };
      for (const auto& [lhs, rhs] : proved) {
        const size_t a = representative(lhs);
        const size_t b = representative(rhs);
        if (a != b) {
          merged[std::max(a, b)] = std::min(a, b);
        }
      }
      for (size_t symbol : problem.allSymbols) {
        merged[symbol] = representative(symbol);
      }
      struct Entry {
        Location location;
        bool swapped;
      };
      std::unordered_map<uint64_t, std::vector<Entry>> buckets;
      {
        RewriteTable table(merged);
        for (size_t side = 0; side < models.size(); ++side) {
          for (size_t i = 0; i < models[side]->stateBits.size(); ++i) {
            std::array<uint32_t, 2> numbers{0, 0};
            bool complete = true;
            for (size_t rail = 0; rail < width && complete; ++rail) {
              const size_t symbol = symbols[side]->at(width * i + rail);
              complete = transitions.contains(symbol) &&
                         (numbers[rail] = table.numberOf(transitions.at(symbol))) != 0;
            }
            if (!complete) {
              continue;
            }
            // Rails ordered by number: two registers whose rails match
            // crosswise land in one bucket with opposite orientation.
            const bool swapped = width == 2 && numbers[0] > numbers[1];
            const uint64_t key = width == 2
                ? (uint64_t{std::min(numbers[0], numbers[1])} << 32) | std::max(numbers[0], numbers[1])
                : numbers[0];
            buckets[key].push_back({{side, i}, swapped});
          }
        }
      }
      size_t added = 0;
      for (const auto& [key, entries] : buckets) {
        const Entry& first = entries.front();
        const size_t firstSymbol = symbols[first.location.first]->at(width * first.location.second);
        for (size_t j = 1; j < entries.size(); ++j) {
          const Entry& other = entries[j];
          const size_t otherSymbol = symbols[other.location.first]->at(width * other.location.second);
          if (representative(firstSymbol) == representative(otherSymbol)) {
            continue;
          }
          const bool swapped = first.swapped != other.swapped;
          // Both rails equal means value and complement coincide (X held):
          // there is nothing to orient, propose the plain equality only.
          if (swapped && (key >> 32) == (key & 0xffffffffu)) {
            continue;  // LCOV_EXCL_LINE: equal rails never bucket as swapped
          }
          added += append(first.location, other.location, swapped);
        }
      }
      if (added == 0) {
        break;
      }
      propagatedCandidates += added;
      auto next = proveInternalRelations(problem, candidates, options, solverType);
      if (next.size() <= proved.size()) {
        break;
      }
      proved = std::move(next);
    }
  }

  size_t binaryRoundCandidates = 0;
  size_t binaryRoundProved = 0;
  size_t dischargedOutputs = 0;
  std::vector<std::pair<DualRailSymbolPair, DualRailSymbolPair>> binaryOnly;
  if (binaryFunctions) {
    // Shapes of one function propagate X differently, so a true register
    // pair can fail the rail check. Retry those pairs in binary semantics,
    // which proves equality from any common initial state. Such a pair
    // closes the outputs that are equal in 0/1 with it; on the rails it only
    // gets the rule that is proved there, see proveRailRules.
    // A pair is already proved when the rail-proved equalities put its two
    // symbols in one class (van Eijk, TCAD 2000). Appearing in some rail pair
    // is not enough: a register's Q and QN rails are proved complementary
    // within one design, so once the rail fixed point converges every symbol
    // appears in a rail pair, and a per-symbol test would drop every
    // cross-design pair that only binary semantics proves.
    std::unordered_map<size_t, size_t> railParent;
    const auto railRoot = [&railParent](size_t symbol) {
      size_t root = symbol;
      for (auto it = railParent.find(root); it != railParent.end() && it->second != root;
           it = railParent.find(root)) {
        root = it->second;
      }
      while (symbol != root) {
        const size_t next = railParent.at(symbol);
        railParent[symbol] = root;
        symbol = next;
      }
      return root;
    };
    for (const auto& [lhs, rhs] : proved) {
      const size_t a = railRoot(lhs);
      const size_t b = railRoot(rhs);
      if (a != b) {
        railParent[std::max(a, b)] = std::min(a, b);
      }
    }
    const auto railProved = [&railRoot](size_t lhs, size_t rhs) {
      return railRoot(lhs) == railRoot(rhs);
    };
    // Every candidate is a hypothesis again: a rail-equal pair is binary
    // equal, and the others need it in the current frame.
    for (const auto& candidate : candidates) {
      for (const auto& [lhs, rhs] : candidate.equalities) {
        if (!railProved(lhs, rhs)) {
          ++binaryRoundCandidates;
          break;
        }
      }
    }
    const auto provedBinary =
        proveInternalRelations(problem, candidates, options, solverType, true);
    BinaryFormulas binary(*problem.lazyTransitions, problem.complementStoringRegisters);
    std::unordered_map<size_t, size_t> zeroRail;
    for (const auto& rails : problem.dualRailStatePairs) {
      zeroRail.emplace(rails.mayBeOne, rails.mayBeZero);
    }
    auto binaryEqual = proved;
    for (const auto& [lhs, rhs] : provedBinary) {
      if (railProved(lhs, rhs)) {
        continue;
      }
      binaryEqual.push_back({lhs, rhs});
      if (binary.isRailOne(lhs) && binary.isRailOne(rhs)) {
        binaryOnly.push_back({{lhs, zeroRail.at(lhs)}, {rhs, zeroRail.at(rhs)}});
      }
    }
    binaryRoundProved = binaryOnly.size();
    dischargedOutputs = dischargeBinaryEqualOutputs(
        model0, model1, binaryEqual, binary, solverType, problem);
    if (hasOpenOutput(problem)) {
      dischargedOutputs += proveOutputsOverKnownPairs(provedBinary, binary, solverType, problem);
    }
    proveRailRules(binaryOnly, {}, proved, solverType, diagnostics, problem);
  }
  problem.sameFrameStateEqualityPairs0.insert(
      problem.sameFrameStateEqualityPairs0.end(), proved.begin(), proved.end());
  const size_t provedByRegisterLearner = proved.size();
  const auto proveOpenOutputsByRules = [&]() {
    if (binaryFunctions && hasOpenOutput(problem)) {
      proveRulesForOpenOutputs(models, symbols, candidates, binaryOnly, proved, solverType,
                               diagnostics, problem);
    }
  };
  // Its classes may relate signals that are X on both sides, so the pass is
  // left out when X equality is disallowed.
  if (options.signalCorrespondence && options.allowXEqualityInInternalRelations &&
      problem.usesDualRailStateEncoding) {
    // Registers are not enough when one design keeps a value the other
    // recomputes: the outputs and the registers then only hold together.
    // Signal correspondence proves them in one induction, from the state the
    // reset window leaves (van Eijk, TCAD 2000).
    const size_t outputs = problem.observedOutputExprs0.size();
    if (problem.structurallyProvedOutputs.size() != outputs) {
      problem.structurallyProvedOutputs.assign(outputs, false);
    }
    const auto discharge = [&problem, outputs](const std::vector<bool>& provedOutputs) {
      for (size_t i = 0; i < outputs && i < provedOutputs.size(); ++i) {
        if (!provedOutputs[i] || problem.structurallyProvedOutputs[i]) {
          continue;
        }
        // Discharged like a structurally identical output; the property is
        // rebuilt by dischargeStructurallyEquivalentOutputs below.
        problem.observedOutputExprs0[i] = BoolExpr::createTrue();
        problem.observedOutputExprs1[i] = BoolExpr::createTrue();
        if (i < problem.dualRailOutputStrictEqualityExprs.size()) {
          problem.dualRailOutputStrictEqualityExprs[i] = BoolExpr::createTrue();
        }
        problem.structurallyProvedOutputs[i] = true;
      }
    };
    // The binary functions come first, for the reason of the binary round:
    // two shapes of one function need not agree on the rails, and the binary
    // logic is half the size. The rail run then takes what is left, outputs
    // that are equal only because both sides are unknown.
    if (binaryFunctions) {
      auto input = binarySignalCorrespondenceInput(model0, model1, candidates, problem);
      input.stepCycles = options.signalCorrespondenceStep;
      discharge(learnSignalCorrespondence(problem, solverType, diagnostics, {}, &input)
                    .provedOutputs);
    }
    proveOpenOutputsByRules();
    const auto learned = learnSignalCorrespondence(problem, solverType, diagnostics);
    discharge(learned.provedOutputs);
    problem.sameFrameStateEqualityPairs0.insert(
        problem.sameFrameStateEqualityPairs0.end(), learned.stateEqualities.begin(),
        learned.stateEqualities.end());
    proved.insert(proved.end(), learned.stateEqualities.begin(),
                  learned.stateEqualities.end());
    if (options.compatibleRegisterGuesses && hasOpenOutput(problem)) {
      // What induction cannot close is left to PDR, with the register pairs
      // simulation suggests as part of its goal.
      problem.guessedCompatibleRegisters = guessCompatibleRegisters(problem);
      if (diagnostics) {
        printf("SEC summary: guessed_compatible_registers=%zu\n",
               problem.guessedCompatibleRegisters.size());
      }
    }
  } else {
    proveOpenOutputsByRules();
  }
  // The conjunction costs nodes that are never freed for every relation, and
  // only the exact IMC engine reads it.
  if (!problem.usesLargeDualRailImc()) {
    for (const auto& [lhs, rhs] : proved) {
      BoolExpr* equality = BoolExpr::Not(BoolExpr::Xor(BoolExpr::Var(lhs), BoolExpr::Var(rhs)));
      problem.learnedInternalRelationInvariant = problem.learnedInternalRelationInvariant == nullptr
          ? equality : BoolExpr::And(problem.learnedInternalRelationInvariant, equality);
    }
  }
  if (diagnostics) {
    printf("SEC summary: internal_relation_candidates=%zu proved_rail_equalities=%zu "
           "allow_x_equality_in_internal_relations=%d name_candidates=%zu "
           "net_name_candidates=%zu driver_candidates=%zu propagated_candidates=%zu "
           "propagation_rounds=%zu function_candidates=%zu\n",
           candidates.size(), provedByRegisterLearner,
           options.allowXEqualityInInternalRelations,
           nameCandidates, netCandidates, driverCandidates, propagatedCandidates,
           propagationRounds, functionCandidates);
    printf("SEC summary: binary_relation_round candidates=%zu binary_pairs=%zu "
           "covering_clauses=%zu compatible_clauses=%zu discharged_outputs=%zu/%zu\n",
           binaryRoundCandidates, binaryRoundProved,
           problem.sameFrameStateImplicationPairs.size(),
           problem.sameFrameStateDisjunctionPairs.size(), dischargedOutputs,
           problem.observedOutputExprs0.size());
    fflush(stdout);
  }
  dischargeStructurallyEquivalentOutputs(problem, diagnostics);
}

size_t dischargeStructurallyEquivalentOutputs(KInductionProblem& problem,
                                              bool diagnostics) {
  const size_t outputs = problem.observedOutputExprs0.size();
  if (outputs == 0 || problem.observedOutputExprs1.size() != outputs) {
    return 0;
  }
  const bool dualRail = problem.usesDualRailStateEncoding;
  if (dualRail && (problem.dualRailObservedOutputs0.size() != outputs ||
                   problem.dualRailObservedOutputs1.size() != outputs)) {
    return 0;
  }

  // Merge: one representative per equality class of the certified same-frame
  // equalities (the proved register pairs and the definitional complement
  // pairs), so that a register of design 1 is read as its design-0 partner.
  std::unordered_map<size_t, size_t> merged;
  auto representative = [&merged](size_t symbol) {
    auto it = merged.find(symbol);
    while (it != merged.end() && it->second != symbol) {
      symbol = it->second;
      it = merged.find(symbol);
    }
    return symbol;
  };
  for (const auto* pairs :
       {&problem.sameFrameStateEqualityPairs0, &problem.sameFrameStateEqualityPairs1}) {
    for (const auto& [lhs, rhs] : *pairs) {
      const size_t a = representative(lhs);
      const size_t b = representative(rhs);
      if (a != b) {
        merged[std::max(a, b)] = std::min(a, b);
      }
    }
  }
  for (auto& [symbol, root] : merged) {
    root = representative(symbol);
  }

  // Hash: two cones get one number exactly when they are the same formula
  // under the merge.  Numbering never builds the rewritten logic.
  RewriteTable table(merged);
  if (problem.structurallyProvedOutputs.size() != outputs) {
    problem.structurallyProvedOutputs.assign(outputs, false);
  }
  size_t discharged = 0;
  for (size_t i = 0; i < outputs; ++i) {
    if (problem.structurallyProvedOutputs[i]) {
      ++discharged;
      continue;
    }
    bool same = false;
    if (dualRail) {
      const auto& rails0 = problem.dualRailObservedOutputs0[i];
      const auto& rails1 = problem.dualRailObservedOutputs1[i];
      const uint32_t one0 = table.numberOf(rails0.mayBeOne);
      const uint32_t zero0 = table.numberOf(rails0.mayBeZero);
      same = one0 != 0 && zero0 != 0 &&
             one0 == table.numberOf(rails1.mayBeOne) &&
             zero0 == table.numberOf(rails1.mayBeZero);
    } else {
      const uint32_t number0 = table.numberOf(problem.observedOutputExprs0[i]);
      same = number0 != 0 && number0 == table.numberOf(problem.observedOutputExprs1[i]);
    }
    if (!same) {
      continue;
    }
    // The cones are one formula over shared inputs and merged registers, so
    // the output pair is equal in every state the equalities hold in, that is
    // in every reachable state.  Nothing is left for an engine to prove.
    problem.observedOutputExprs0[i] = BoolExpr::createTrue();
    problem.observedOutputExprs1[i] = BoolExpr::createTrue();
    if (problem.dualRailOutputStrictEqualityExprs.size() == outputs) {
      problem.dualRailOutputStrictEqualityExprs[i] = BoolExpr::createTrue();
    }
    problem.structurallyProvedOutputs[i] = true;
    ++discharged;
  }
  if (discharged != 0) {
    // Both encodings build the property as the conjunction of the per-output
    // equalities and share it with the induction property.
    BoolExpr* property = BoolExpr::createTrue();
    for (size_t i = 0; i < outputs; ++i) {
      property = BoolExpr::And(
          property,
          makeEqualityExpr(problem.observedOutputExprs0[i], problem.observedOutputExprs1[i]));
    }
    problem.property = BoolExpr::simplify(property);
    problem.bad = BoolExpr::simplify(BoolExpr::Not(problem.property));
    problem.inductionProperty = problem.property;
    problem.inductionBad = problem.bad;
  }
  if (diagnostics) {
    printf("SEC summary: structurally_proved_outputs=%zu of %zu merged_equalities=%zu\n",
           discharged, outputs, merged.size());
    fflush(stdout);
  }
  return discharged;
}

void mergeProvedStateRelations(KInductionProblem& problem, bool diagnostics) {
  if (problem.sameFrameStateEqualityPairs0.empty() &&
      problem.sameFrameStateEqualityPairs1.empty()) {
    return;
  }
  // The merge changes every formula's support, which lazily remapped problems
  // derive from design-local sources, so such a problem is materialized first.
  // Materializing a very large design costs the memory the lazy store exists
  // to save; those keep their relations as frame constraints only.
  constexpr size_t kMergeStateSymbolLimit = size_t{1} << 17;
  const size_t stateCount = problem.state0Symbols.size() +
                            problem.state1Symbols.size() +
                            problem.auxiliaryStateSymbols.size();
  if (problem.lazyTransitions != nullptr && stateCount > kMergeStateSymbolLimit) {
    if (diagnostics) {
      printf("SEC diag: merged state symbols skipped: %zu state symbols\n", stateCount);
      fflush(stdout);
    }
    return;
  }
  // Union-find over the equality pairs; the smallest symbol represents a class.
  std::unordered_map<size_t, size_t> parent;
  const auto find = [&parent](size_t symbol) {
    size_t root = symbol;
    for (auto it = parent.find(root); it != parent.end() && it->second != root;
         it = parent.find(root)) {
      root = it->second;
    }
    while (symbol != root) {
      const size_t next = parent.at(symbol);
      parent[symbol] = root;
      symbol = next;
    }
    return root;
  };
  for (const auto* pairs : {&problem.sameFrameStateEqualityPairs0,
                            &problem.sameFrameStateEqualityPairs1}) {
    for (const auto& [lhs, rhs] : *pairs) {
      const size_t a = find(lhs);
      const size_t b = find(rhs);
      if (a != b) {
        parent[std::max(a, b)] = std::min(a, b);
      }
    }
  }
  std::unordered_map<size_t, size_t> merged;
  for (const auto& [symbol, _] : parent) {
    if (const size_t representative = find(symbol); representative != symbol) {
      merged.emplace(symbol, representative);
    }
  }
  if (merged.empty()) {
    return;
  }
  if (problem.lazyTransitions != nullptr) {
    TransitionExprResolver transitions(problem);
    auto& store = *problem.lazyTransitions;
    const auto materialize = [&](const std::vector<size_t>& symbols,
                                 std::vector<std::pair<size_t, BoolExpr*>>& eager) {
      for (const size_t symbol : symbols) {
        if (store.sourceByStateSymbol.find(symbol) != store.sourceByStateSymbol.end()) {
          eager.emplace_back(symbol, transitions.at(symbol));
        }
      }
    };
    materialize(problem.state0Symbols, problem.transitions0);
    materialize(problem.state1Symbols, problem.transitions1);
    store.sourceByStateSymbol.clear();
    store.remappedByStateSymbol.clear();
    store.supportByStateSymbol.clear();
    store.nodeCountByStateSymbol.clear();
    for (auto& memo : store.remapMemoByDesign) {
      memo.clear();
    }
    for (auto& memo : store.dualRailRemapMemoByDesign) {
      memo.clear();
    }
  }
  std::unordered_map<BoolExpr*, BoolExpr*> canonical;
  const auto rewrite = [&](BoolExpr*& expr) {
    if (expr != nullptr) {
      expr = canonicalUnderMerge(expr, merged, canonical);
    }
  };
  for (auto* transitions : {&problem.transitions0, &problem.transitions1,
                            &problem.auxiliaryTransitions}) {
    for (auto& [_, expr] : *transitions) {
      rewrite(expr);
    }
  }
  for (auto* exprs : {&problem.observedOutputExprs0, &problem.observedOutputExprs1,
                      &problem.dualRailOutputStrictEqualityExprs}) {
    for (auto& expr : *exprs) {
      rewrite(expr);
    }
  }
  for (auto* outputs :
       {&problem.dualRailObservedOutputs0, &problem.dualRailObservedOutputs1}) {
    for (auto& output : *outputs) {
      rewrite(output.mayBeOne);
      rewrite(output.mayBeZero);
    }
  }
  rewrite(problem.property);
  rewrite(problem.bad);
  rewrite(problem.inductionProperty);
  rewrite(problem.inductionBad);
  problem.inductionTransitionSupportCache.reset();
  if (diagnostics) {
    size_t sharedOutputs = 0;
    for (size_t i = 0; i < problem.observedOutputExprs0.size() &&
                       i < problem.observedOutputExprs1.size(); ++i) {
      sharedOutputs += problem.observedOutputExprs0[i] == problem.observedOutputExprs1[i] ? 1 : 0;
    }
    printf("SEC diag: merged state symbols=%zu identical_output_formulas=%zu/%zu\n",
           merged.size(), sharedOutputs, problem.observedOutputExprs0.size());
    fflush(stdout);
  }
}
}  // namespace KEPLER_FORMAL::SEC
