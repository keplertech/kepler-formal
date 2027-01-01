// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "proof/CombinationalCheck.h"

#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "BoolExpr.h"
#include "clocks/SecClockModel.h"
#include "kinduction/SatEncoding.h"
#include "proof/InternalRelations.h"

namespace KEPLER_FORMAL::SEC {
namespace {

constexpr size_t kNone = std::numeric_limits<size_t>::max();

using Places = std::unordered_map<size_t, BoolExpr*>;

BoolExpr* invertIf(BoolExpr* expr, bool invert) { return invert ? BoolExpr::Not(expr) : expr; }

// One storage element. Its variable stands for the value it stores: a state bit
// that is the complement of that value is read through an inverter, and so is
// the inverted output of a flip-flop with two outputs, which is no second
// register (Raffelsieper, "Cell Libraries and Verification", PhD thesis, TU
// Eindhoven, 2011, section 2.3).
struct Register {
  SignalKey key;
  size_t var = 0;
  // Whether the state bit is the complement of the value.
  bool complement = false;
  std::vector<SignalKey> inverseOutputs;
  BoolExpr* next = nullptr;
  // Whether the other outputs are always the inverse of the first one.
  std::vector<std::pair<BoolExpr*, BoolExpr*>> conditions;
  std::optional<bool> start;
  // Whether it can be compared at all.
  bool isSound = true;
  bool isUnknownConstant = false;
  // Whether it holds the data of a clocked read of a memory, which only a name
  // pairs.
  bool isMemoryRead = false;
  size_t partner = kNone;
  // Whether the partner holds the complement.
  bool isInverted = false;
};

// The registers of one design, and its formulas over their values.
class Design {
 public:
  explicit Design(const SequentialDesignModel& model) : model_(model) {
    std::unordered_set<SignalKey, SignalKeyHash> levels;
    for (const auto& key : model.clockLevelInputs) {
      levels.insert(SequentialDesignModel::clockLevelStateKey(key));
    }
    const std::unordered_set<SignalKey, SignalKeyHash> states(model.stateBits.begin(),
                                                              model.stateBits.end());
    std::unordered_map<SignalKey, std::vector<SignalKey>, SignalKeyHash> inversesOf;
    std::unordered_set<SignalKey, SignalKeyHash> inverses;
    for (const auto& relation : model.complementedStateRelations) {
      if (states.contains(relation.primaryKey) && states.contains(relation.complementedKey) &&
          inverses.insert(relation.complementedKey).second) {
        inversesOf[relation.primaryKey].push_back(relation.complementedKey);
      }
    }
    for (const auto& key : model.stateBits) {
      if (levels.contains(key) || inverses.contains(key)) {
        continue;
      }
      Register& reg = registers.emplace_back();
      reg.key = key;
      reg.var = model.inputVarByKey.at(key);
      reg.complement = model.complementStoringStates.contains(key);
      reg.isUnknownConstant = SequentialDesignModel::isUnknownConstant(key);
      reg.isMemoryRead = model.memoryReadRegisters.contains(key);
      BoolExpr* shown = invertIf(BoolExpr::Var(reg.var), reg.complement);
      if (reg.complement) {
        places_.emplace(reg.var, shown);
      }
      if (const auto it = inversesOf.find(key); it != inversesOf.end()) {
        reg.inverseOutputs = it->second;
        for (const auto& inverse : it->second) {
          places_.emplace(model.inputVarByKey.at(inverse), BoolExpr::Not(shown));
        }
      }
    }
    for (Register& reg : registers) {
      BoolExpr* shown = nextOf(reg.key);
      if (shown == nullptr) {
        reg.isSound = false;
        continue;
      }
      reg.next = invertIf(shown, reg.complement);
      addStart(reg, reg.key, reg.complement);
      for (const auto& inverse : reg.inverseOutputs) {
        BoolExpr* other = nextOf(inverse);
        if (other == nullptr) {
          reg.isSound = false;
          break;
        }
        reg.conditions.emplace_back(other, BoolExpr::Not(shown));
        addStart(reg, inverse, !reg.complement);
      }
    }
  }

  BoolExpr* output(const SignalKey& key) {
    return rewrite(model_.observedOutputExprByKey.at(key));
  }

  const SequentialDesignModel& model() const { return model_; }

  std::vector<Register> registers;

 private:
  BoolExpr* rewrite(BoolExpr* expr) {
    return places_.empty() ? expr : substituteBoolExprVariableExpressions(expr, places_, memo_);
  }

  BoolExpr* nextOf(const SignalKey& key) {
    const auto it = model_.nextStateExprByStateKey.find(key);
    return it == model_.nextStateExprByStateKey.end() ? nullptr : rewrite(it->second);
  }

  // The declared start value, which two outputs of a flip-flop have to agree on.
  void addStart(Register& reg, const SignalKey& key, bool complement) {
    const auto it = model_.initialStateValueByKey.find(key);
    if (it == model_.initialStateValueByKey.end()) {
      return;
    }
    const bool value = it->second != complement;
    reg.isSound = reg.isSound && reg.start.value_or(value) == value;
    reg.start = value;
  }

  const SequentialDesignModel& model_;
  Places places_;
  std::unordered_map<BoolExpr*, BoolExpr*> memo_;
};

void pair(std::array<Design, 2>& designs, size_t register0, size_t register1, bool isInverted) {
  designs[0].registers[register0].partner = register1;
  designs[1].registers[register1].partner = register0;
  designs[0].registers[register0].isInverted = isInverted;
  designs[1].registers[register1].isInverted = isInverted;
}

// The names of a register, each with whether the register stores the complement of
// what the name stands for.
using Names = std::map<std::string, bool>;

Names instanceNames(const SequentialDesignModel& model, const Register& reg) {
  const auto name = model.displayNameByKey.find(reg.key);
  return name == model.displayNameByKey.end() || name->second.empty() ? Names{}
                                                                      : Names{{name->second, false}};
}

Names netNames(const SequentialDesignModel& model, const Register& reg) {
  Names names;
  const auto add = [&](const SignalKey& key, bool complement) {
    if (const auto net = model.outputNetNameByKey.find(key);
        net != model.outputNetNameByKey.end() && !net->second.empty()) {
      names.emplace(net->second, complement);
    }
  };
  add(reg.key, reg.complement);
  for (const auto& inverse : reg.inverseOutputs) {
    add(inverse, !reg.complement);
  }
  return names;
}

Names registerNames(const SequentialDesignModel& model, const Register& reg) {
  Names names = sharedRegisterNames(model, reg.key);
  for (auto& [_, complement] : names) {
    complement = complement != reg.complement;
  }
  return names;
}

// Pairs the registers left that have a name in common. A name that two registers of
// one design have says nothing.
void pairByNames(std::array<Design, 2>& designs,
                 Names (*namesOf)(const SequentialDesignModel&, const Register&)) {
  struct Named {
    size_t position = kNone;
    bool complement = false;
  };
  std::array<std::map<std::string, Named>, 2> byName;
  for (size_t d = 0; d < 2; ++d) {
    const auto& registers = designs[d].registers;
    for (size_t i = 0; i < registers.size(); ++i) {
      if (registers[i].partner != kNone || registers[i].isUnknownConstant) {
        continue;
      }
      for (const auto& [name, complement] : namesOf(designs[d].model(), registers[i])) {
        const auto [it, isNew] = byName[d].try_emplace(name, Named{i, complement});
        if (!isNew) {
          it->second.position = kNone;
        }
      }
    }
  }
  for (const auto& [name, named0] : byName[0]) {
    const auto named1 = byName[1].find(name);
    if (named1 != byName[1].end() && named0.position != kNone &&
        named1->second.position != kNone &&
        designs[0].registers[named0.position].partner == kNone &&
        designs[1].registers[named1->second.position].partner == kNone) {
      pair(designs, named0.position, named1->second.position,
           named0.complement != named1->second.complement);
    }
  }
}

// State bits that stand for an unknown constant are no registers, and their names
// are numbers of the netlist. They are paired in their order, among themselves. What
// a memory gives outside its rows is a value of its own in each design, and pairs
// with nothing.
void pairUnknownConstants(std::array<Design, 2>& designs) {
  std::array<std::vector<size_t>, 2> constants;
  for (size_t d = 0; d < 2; ++d) {
    for (size_t i = 0; i < designs[d].registers.size(); ++i) {
      if (designs[d].registers[i].isUnknownConstant &&
          !SequentialDesignModel::isUnknownOfMemory(designs[d].registers[i].key)) {
        constants[d].push_back(i);
      }
    }
  }
  for (size_t i = 0; constants[0].size() == constants[1].size() && i < constants[0].size(); ++i) {
    pair(designs, constants[0][i], constants[1][i], false);
  }
}

// The formulas of both designs over the variables of the first one: paired
// registers and shared inputs have one variable. Any other variable of the second
// design is moved out of the way.
class SharedFormulas {
 public:
  SharedFormulas(const std::array<Design, 2>& designs, const StartStateRequest& request,
                 const std::vector<std::array<BoolExpr*, 2>>& outputs)
      : designs_(designs), offset_(request.models[0]->nextSyntheticVarID()) {
    std::array<std::unordered_map<SignalKey, size_t, SignalKeyHash>, 2> levels;
    for (size_t d = 0; d < 2; ++d) {
      for (const auto& key : request.models[d]->clockLevelInputs) {
        levels[d].emplace(key, request.models[d]->inputVarByKey.at(
                                   SequentialDesignModel::clockLevelStateKey(key)));
      }
    }
    const auto share = [&](size_t var0, size_t var1) {
      shared_.insert(var0);
      places_.insert_or_assign(var1, BoolExpr::Var(var0));
    };
    moveVariables(outputs);
    for (const auto& keys : request.inputs) {
      share(request.models[0]->inputVarByKey.at(keys[0]),
            request.models[1]->inputVarByKey.at(keys[1]));
      const auto level0 = levels[0].find(keys[0]);
      const auto level1 = levels[1].find(keys[1]);
      if (level0 != levels[0].end() && level1 != levels[1].end()) {
        share(level0->second, level1->second);
      }
    }
    for (const Register& reg : designs[1].registers) {
      if (reg.partner != kNone) {
        places_.insert_or_assign(
            reg.var, invertIf(BoolExpr::Var(designs[0].registers[reg.partner].var),
                              reg.isInverted));
      }
    }
  }

  BoolExpr* of(size_t design, BoolExpr* expr) {
    return design == 0 ? expr : substituteBoolExprVariableExpressions(expr, places_, memo_);
  }

  // The variable of a register of a design without a partner.
  size_t variable(size_t design, const Register& reg) const {
    return design == 0 ? reg.var : offset_ + reg.var;
  }

  // Whether it is an input, or the value of one before the step.
  bool isShared(size_t var) const { return var < 2 || shared_.contains(var); }

 private:
  void moveVariables(const std::vector<std::array<BoolExpr*, 2>>& outputs) {
    std::vector<BoolExpr*> stack;
    for (const auto& output : outputs) {
      stack.push_back(output[1]);
    }
    for (const Register& reg : designs_[1].registers) {
      if (reg.isSound) {
        stack.push_back(reg.next);
      }
      for (const auto& [lhs, rhs] : reg.conditions) {
        stack.push_back(lhs);
        stack.push_back(rhs);
      }
    }
    std::unordered_set<BoolExpr*> seen;
    while (stack.size() != 0) {
      BoolExpr* node = stack.back();
      stack.pop_back();
      if (node == nullptr || !seen.insert(node).second) {
        continue;
      }
      if (node->getOp() != Op::VAR) {
        stack.push_back(node->getLeft());
        stack.push_back(node->getRight());
      } else if (node->getId() >= 2) {
        places_.emplace(node->getId(), BoolExpr::Var(offset_ + node->getId()));
      }
    }
  }

  const std::array<Design, 2>& designs_;
  const size_t offset_;
  std::unordered_set<size_t> shared_;
  Places places_;
  std::unordered_map<BoolExpr*, BoolExpr*> memo_;
};

// Pairs the registers left by their next-state functions: the two that random
// simulation tells apart from all others, but not from each other.
void pairByFunction(std::array<Design, 2>& designs, SharedFormulas& formulas) {
  std::vector<std::pair<size_t, BoolExpr*>> functions;
  std::vector<std::array<size_t, 2>> places;
  for (size_t d = 0; d < 2; ++d) {
    for (size_t i = 0; i < designs[d].registers.size(); ++i) {
      const Register& reg = designs[d].registers[i];
      if (reg.partner != kNone || reg.isUnknownConstant || reg.isMemoryRead || !reg.isSound) {
        continue;
      }
      BoolExpr* next = formulas.of(d, reg.next);
      const size_t var = formulas.variable(d, reg);
      // A register that only keeps its value has no function to compare.
      if (next != BoolExpr::Var(var)) {
        functions.emplace_back(var, next);
        places.push_back({d, i});
      }
    }
  }
  const auto classOf = classesByFunction(functions);
  std::map<size_t, std::array<std::vector<size_t>, 2>> members;
  for (size_t i = 0; i < classOf.size(); ++i) {
    members[classOf[i]][places[i][0]].push_back(places[i][1]);
  }
  for (const auto& [_, sides] : members) {
    if (sides[0].size() == 1 && sides[1].size() == 1) {
      pair(designs, sides[0].front(), sides[1].front(), false);
    }
  }
}

// Takes the partner from every register of `design` that has a copy without one:
// the other design has fewer registers in their place. Copies have one function
// once every register is read through its class.
void unpairCopies(std::array<Design, 2>& designs, size_t design,
                  const std::set<size_t>& inputs) {
  auto& registers = designs[design].registers;
  // Copies read the same inputs, which is quick to compare.
  const auto inputsOf = [&](const Register& reg) {
    std::vector<size_t> read;
    for (const size_t var : reg.next->getSupportVars()) {
      if (inputs.contains(var)) {
        read.push_back(var);
      }
    }
    return read;
  };
  const auto canHaveCopy = [](const Register& reg) {
    return reg.isSound && !reg.isUnknownConstant;
  };
  std::set<std::vector<size_t>> wanted;
  for (const Register& reg : registers) {
    if (reg.partner == kNone && canHaveCopy(reg)) {
      wanted.insert(inputsOf(reg));
    }
  }
  if (wanted.empty()) {
    return;
  }
  std::vector<std::pair<size_t, BoolExpr*>> functions;
  std::vector<size_t> places;
  for (size_t i = 0; i < registers.size(); ++i) {
    if (canHaveCopy(registers[i]) && wanted.contains(inputsOf(registers[i]))) {
      functions.emplace_back(registers[i].var, registers[i].next);
      places.push_back(i);
    }
  }
  const auto classOf = classesByFunction(functions);
  std::map<size_t, std::vector<size_t>> members;
  Places classes;
  for (size_t i = 0; i < classOf.size(); ++i) {
    members[classOf[i]].push_back(i);
    classes.emplace(functions[i].first,
                    BoolExpr::Var(functions[members[classOf[i]].front()].first));
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  for (const auto& [_, positions] : members) {
    std::map<BoolExpr*, std::pair<bool, std::vector<size_t>>> copies;
    for (const size_t i : positions) {
      auto& [isOpen, same] =
          copies[substituteBoolExprVariableExpressions(functions[i].second, classes, memo)];
      isOpen = isOpen || registers[places[i]].partner == kNone;
      same.push_back(places[i]);
    }
    for (const auto& [function, group] : copies) {
      for (const size_t i : group.second) {
        if (group.first && registers[i].partner != kNone) {
          designs[1 - design].registers[registers[i].partner].partner = kNone;
          registers[i].partner = kNone;
        }
      }
    }
  }
}

// What the formulas read, and who reads them. An item is an output or a pair of
// registers, which a variable stands for.
class Dependencies {
 public:
  size_t addItem(const std::vector<BoolExpr*>& formulas, size_t var) {
    std::vector<uint32_t> roots;
    for (BoolExpr* formula : formulas) {
      roots.push_back(add(formula));
    }
    const uint32_t item = newNode();
    for (const uint32_t root : roots) {
      connect(root, item);
    }
    if (var != kNone) {
      itemOfVar_.emplace(var, item);
    }
    return item;
  }

  // Connects each item with the variable that stands for it, and returns the
  // variables without an item.
  std::vector<size_t> finish() {
    std::vector<size_t> others;
    for (const auto& [var, node] : nodeOfVar_) {
      if (const auto it = itemOfVar_.find(var); it != itemOfVar_.end()) {
        connect(it->second, node);
      } else {
        others.push_back(var);
      }
    }
    isLeft_.resize(readers_.size());
    return others;
  }

  void leaveOutVariable(size_t var) { leaveOut(nodeOfVar_.at(var)); }

  // Leaves out the item and everything that reads it, through other registers.
  void leaveOut(size_t item) { walk({static_cast<uint32_t>(item)}, readers_, isLeft_); }
  bool isLeftOut(size_t item) const { return isLeft_[item]; }

  // Whether each node is behind one of `items`.
  std::vector<bool> behind(const std::vector<size_t>& items) const {
    std::vector<bool> reached(readers_.size());
    walk({items.begin(), items.end()}, reads_, reached);
    return reached;
  }

 private:
  using Edges = std::vector<std::vector<uint32_t>>;

  static void walk(std::vector<uint32_t> stack, const Edges& edges, std::vector<bool>& reached) {
    while (stack.size() != 0) {
      const uint32_t node = stack.back();
      stack.pop_back();
      if (!reached[node]) {
        reached[node] = true;
        stack.insert(stack.end(), edges[node].begin(), edges[node].end());
      }
    }
  }

  uint32_t newNode() {
    readers_.emplace_back();
    reads_.emplace_back();
    return static_cast<uint32_t>(readers_.size() - 1);
  }

  void connect(uint32_t read, uint32_t reader) {
    readers_[read].push_back(reader);
    reads_[reader].push_back(read);
  }

  uint32_t add(BoolExpr* root) {
    std::vector<BoolExpr*> stack{root};
    const auto known = nodeOf_.find(root);
    if (known != nodeOf_.end()) {
      return known->second;
    }
    nodeOf_.emplace(root, newNode());
    while (stack.size() != 0) {
      BoolExpr* expr = stack.back();
      stack.pop_back();
      const uint32_t node = nodeOf_.at(expr);
      if (expr->getOp() == Op::VAR) {
        if (expr->getId() >= 2) {
          nodeOfVar_.emplace(expr->getId(), node);
        }
        continue;
      }
      for (BoolExpr* child : {expr->getLeft(), expr->getRight()}) {
        if (child == nullptr) {
          continue;
        }
        if (!nodeOf_.contains(child)) {
          nodeOf_.emplace(child, newNode());
          stack.push_back(child);
        }
        connect(nodeOf_.at(child), node);
      }
    }
    return nodeOf_.at(root);
  }

  Edges readers_;
  Edges reads_;
  std::vector<bool> isLeft_;
  std::unordered_map<BoolExpr*, uint32_t> nodeOf_;
  std::map<size_t, uint32_t> nodeOfVar_;
  std::unordered_map<size_t, uint32_t> itemOfVar_;
};

// Whether two formulas have the same value for every value of their variables. Not
// known is no.
class Comparison {
 public:
  explicit Comparison(Config::SolverType solverType)
      : scope_(budget_),
        solver_(SATSolverWrapper::assumptionSolverTypeFor(solverType)),
        encoder_(solver_, {}, true) {}

  bool isEqual(BoolExpr* lhs, BoolExpr* rhs) {
    BoolExpr* difference = BoolExpr::Xor(lhs, rhs);
    if (lhs == rhs || difference == BoolExpr::createFalse()) {
      return true;
    }
    if (difference == BoolExpr::createTrue()) {
      return false;
    }
    const int literal = encoder_.encode(difference);
    if (solver_.solveWithAssumptionsStatus({literal}, kConflicts, kDecisions, kTicks) !=
        SATSolverWrapper::SolveStatus::Unsat) {
      return false;
    }
    solver_.addClause({-literal});
    return true;
  }

 private:
  // The work that one comparison may take, and ten times that for all of them.
  static constexpr int64_t kConflicts = 100000;
  static constexpr int64_t kDecisions = 10000000;
  static constexpr int64_t kTicks = 1000000000;
  SATSolverWrapper::CadicalWorkBudget budget_{10 * kConflicts, 10 * kDecisions, 10 * kTicks};
  SATSolverWrapper::ScopedCadicalWorkBudget scope_;
  SATSolverWrapper solver_;
  FrameFormulaEncoder encoder_;
};

// Takes what a memory gives outside its rows out of every output and next value of
// one design that does not depend on it, as in `r > 12 ? 0 : m[r]`.
//
// This data is an input of the design (Baumgartner, Case and Mony, "Coping with
// Moore's Law (and More): Supporting Arrays in State-of-the-Art Model Checkers",
// FMCAD 2010, definition 1 and the text after definition 2). A function depends on
// an argument if it differs between the argument at 0 and at 1 (Bryant,
// "Graph-Based Algorithms for Boolean Function Manipulation", IEEE Transactions on
// Computers, 1986, section 1.1). It depends on none of these inputs exactly if it is
// equal to itself with all of them at 0, which one comparison decides, and that
// formula, an equal one, takes its place (FMCAD 2010, definition 3).
void dropUnusedDataOutsideRows(Design& design, std::vector<BoolExpr*>& outputs,
                               Comparison& comparison) {
  Places atZero;
  for (const Register& reg : design.registers) {
    if (SequentialDesignModel::isUnknownOutsideRows(reg.key)) {
      atZero.emplace(reg.var, BoolExpr::createFalse());
    }
  }
  std::unordered_map<BoolExpr*, BoolExpr*> memo;
  const auto drop = [&](BoolExpr*& formula) {
    BoolExpr* without = substituteBoolExprVariableExpressions(formula, atZero, memo);
    if (without != formula && comparison.isEqual(formula, without)) {
      formula = without;
    }
  };
  for (Register& reg : design.registers) {
    drop(reg.next);
    for (auto& [lhs, rhs] : reg.conditions) {
      drop(lhs);
      drop(rhs);
    }
  }
  for (BoolExpr*& output : outputs) {
    drop(output);
  }
}

}  // namespace

CombinationalCheck checkCombinationally(const StartStateRequest& request,
                                        Config::SolverType solverType) {
  std::array<Design, 2> designs{Design(*request.models[0]), Design(*request.models[1])};
  std::array<std::vector<BoolExpr*>, 2> outputsOf;
  for (const auto& keys : request.outputs) {
    for (size_t d = 0; d < 2; ++d) {
      outputsOf[d].push_back(designs[d].output(keys[d]));
    }
  }
  {
    // With a work limit of its own, so that the comparison below has all of its.
    Comparison comparison(solverType);
    for (size_t d = 0; d < 2; ++d) {
      dropUnusedDataOutsideRows(designs[d], outputsOf[d], comparison);
    }
  }
  std::vector<std::array<BoolExpr*, 2>> outputs;
  std::array<std::set<size_t>, 2> inputs;
  for (size_t i = 0; i < request.outputs.size(); ++i) {
    outputs.push_back({outputsOf[0][i], outputsOf[1][i]});
  }
  for (const auto& keys : request.inputs) {
    for (size_t d = 0; d < 2; ++d) {
      inputs[d].insert(request.models[d]->inputVarByKey.at(keys[d]));
    }
  }

  // The match: guesses, which the comparison below decides on.
  pairUnknownConstants(designs);
  pairByNames(designs, instanceNames);
  pairByNames(designs, netNames);
  pairByNames(designs, registerNames);
  {
    SharedFormulas formulas(designs, request, outputs);
    pairByFunction(designs, formulas);
  }
  for (size_t d = 0; d < 2; ++d) {
    unpairCopies(designs, d, inputs[d]);
  }

  SharedFormulas formulas(designs, request, outputs);
  CombinationalCheck result;
  result.proved.resize(outputs.size());
  Dependencies dependencies;
  struct Pair {
    size_t item = 0;
    bool isOpen = false;
    std::vector<std::pair<BoolExpr*, BoolExpr*>> conditions;
  };
  std::vector<Pair> pairs;
  for (size_t d = 0; d < 2; ++d) {
    result.registers[d] = designs[d].registers.size();
  }
  for (const Register& reg0 : designs[0].registers) {
    if (reg0.partner == kNone) {
      continue;
    }
    ++result.pairs;
    const Register& reg1 = designs[1].registers[reg0.partner];
    Pair& item = pairs.emplace_back();
    std::vector<BoolExpr*> read;
    if (reg0.isSound && reg1.isSound) {
      item.conditions.emplace_back(reg0.next,
                                   invertIf(formulas.of(1, reg1.next), reg0.isInverted));
      for (size_t d = 0; d < 2; ++d) {
        for (const auto& [lhs, rhs] : (d == 0 ? reg0 : reg1).conditions) {
          item.conditions.emplace_back(formulas.of(d, lhs), formulas.of(d, rhs));
        }
      }
      for (const auto& [lhs, rhs] : item.conditions) {
        read.push_back(lhs);
        read.push_back(rhs);
      }
    }
    const bool startsAlike =
        reg0.start.has_value() == reg1.start.has_value() &&
        (!reg0.start.has_value() || *reg0.start == (*reg1.start != reg0.isInverted));
    item.isOpen = reg0.isSound && reg1.isSound && startsAlike;
    item.item = dependencies.addItem(read, reg0.var);
  }
  std::vector<size_t> outputItems;
  for (auto& output : outputs) {
    output[1] = formulas.of(1, output[1]);
    outputItems.push_back(dependencies.addItem({output[0], output[1]}, kNone));
  }
  // A register without a partner has no item, and neither has anything that the
  // models leave out.
  for (const size_t var : dependencies.finish()) {
    if (!formulas.isShared(var)) {
      dependencies.leaveOutVariable(var);
    }
  }
  for (const Pair& item : pairs) {
    if (!item.isOpen) {
      dependencies.leaveOut(item.item);
    }
  }

  // Only the registers behind an output that can still be proved are compared.
  std::vector<size_t> candidates;
  for (const size_t item : outputItems) {
    if (!dependencies.isLeftOut(item)) {
      candidates.push_back(item);
    }
  }
  const std::vector<bool> isNeeded = dependencies.behind(candidates);
  Comparison comparison(solverType);
  for (const Pair& item : pairs) {
    if (!isNeeded[item.item] || dependencies.isLeftOut(item.item)) {
      continue;
    }
    for (const auto& [lhs, rhs] : item.conditions) {
      if (!comparison.isEqual(lhs, rhs)) {
        dependencies.leaveOut(item.item);
        break;
      }
    }
  }
  for (size_t i = 0; i < outputs.size(); ++i) {
    result.proved[i] = !dependencies.isLeftOut(outputItems[i]) &&
                       comparison.isEqual(outputs[i][0], outputs[i][1]);
  }
  return result;
}

}  // namespace KEPLER_FORMAL::SEC
