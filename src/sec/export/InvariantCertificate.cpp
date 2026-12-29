// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "export/InvariantCertificate.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "../../sat/SATSolverWrapper.h"
#include "BoolExpr.h"
#include "kinduction/KInductionProblem.h"
#include "pdr/PDREngine.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using Kind = SafetyModel::Kind;
using NodeId = SafetyModel::NodeId;
using SolveStatus = SATSolverWrapper::SolveStatus;

// Counted solver work of one search, so that an export cannot hold up a run
// without end. The counts do not depend on the machine.
constexpr uint64_t kConflictBudget = 2000000;
constexpr uint64_t kDecisionBudget = 1000000000;
constexpr uint64_t kTickBudget = 6000000000ULL;

// Steps of the simulation that proposes equal registers, 64 runs at once.
constexpr size_t kSimulatedSteps = 256;

// A proof over several steps repeats the logic once per step. It is not tried
// above this many gates in all: Lean needs about a minute and 2 GB of memory for
// 50000 of them in one lemma.
constexpr size_t kUnrolledGates = size_t{1} << 17;

// The same for the one run of reachability, about three times what the c4004 CPU
// pair of docs/lean-export.md needs, and its number of frames.
constexpr uint64_t kReachabilityConflictBudget = 2400000;
constexpr uint64_t kReachabilityDecisionBudget = 400000000;
constexpr uint64_t kReachabilityTickBudget = 40000000000ULL;
constexpr size_t kReachabilityFrames = 200;

struct BudgetExhausted : std::runtime_error {
  using std::runtime_error::runtime_error;
};

// Literals of the solver, with the two constants folded away.
constexpr int kTrue = std::numeric_limits<int>::max();
constexpr int kFalse = -kTrue;

class Gates {
 public:
  explicit Gates(Config::SolverType solverType)
      : solver_(SATSolverWrapper::assumptionSolverTypeFor(solverType)) {}

  int variable() { return solver_.newVar() + 2; }

  void clause(std::vector<int> literals) {
    std::erase(literals, kFalse);
    if (std::find(literals.begin(), literals.end(), kTrue) == literals.end()) {
      // An empty clause cannot be handed over; two units say the same.
      if (literals.empty()) {
        literals.push_back(variable());
        solver_.addClause({-literals.front()});
      }
      solver_.addClause(literals);
    }
  }

  int conjunction(int a, int b) {
    if (a == kFalse || b == kFalse || a == -b) {
      return kFalse;
    }
    if (a == kTrue || a == b) {
      return b;
    }
    if (b == kTrue) {
      return a;
    }
    const int result = variable();
    clause({-result, a});
    clause({-result, b});
    clause({result, -a, -b});
    return result;
  }

  int exclusive(int a, int b) {
    if (a == kTrue || a == kFalse) {
      return a == kTrue ? -b : b;
    }
    if (b == kTrue || b == kFalse) {
      return b == kTrue ? -a : a;
    }
    if (a == b || a == -b) {
      return a == b ? kFalse : kTrue;
    }
    const int result = variable();
    clause({-result, a, b});
    clause({-result, -a, -b});
    clause({result, -a, b});
    clause({result, a, -b});
    return result;
  }

  // True when the literals can hold together.
  bool satisfiable(std::vector<int> assumptions) {
    std::erase(assumptions, kTrue);
    if (std::find(assumptions.begin(), assumptions.end(), kFalse) !=
        assumptions.end()) {
      core_.clear();
      return false;
    }
    const auto status = solver_.solveWithAssumptionsStatus(assumptions);
    if (status == SolveStatus::Unknown) {
      throw BudgetExhausted("the search for a certificate reached its work limit");
    }
    if (status == SolveStatus::Unsat) {
      const auto failed = solver_.failedAssumptions();
      core_ = {failed.begin(), failed.end()};
    }
    return status == SolveStatus::Sat;
  }

  // After an unsatisfiable question: whether its answer used this literal.
  bool used(int assumption) const { return core_.contains(assumption); }

  bool value(int literal) const {
    return literal == kTrue ||
           (literal != kFalse && solver_.getLiteralValue(literal));
  }

 private:
  SATSolverWrapper solver_;
  std::set<int> core_;
};

// One step of the model over given state and input literals.
class Step {
 public:
  Step(const SafetyModel& model, Gates& gates, std::vector<int> states,
       std::vector<int> inputs)
      : model_(model), gates_(gates), literals_(model.nodes.size(), 0) {
    literals_[0] = kFalse;
    literals_[1] = kTrue;
    for (size_t i = 0; i < states.size(); ++i) {
      literals_[model.states[i].node] = states[i];
    }
    for (size_t i = 0; i < inputs.size(); ++i) {
      literals_[model.inputs[i].node] = inputs[i];
    }
  }

  int at(NodeId root) {
    std::vector<NodeId> stack{root};
    while (!stack.empty()) {
      const NodeId id = stack.back();
      const auto& node = model_.nodes[id];
      if (literals_[id] != 0) {
        stack.pop_back();
        continue;
      }
      const int left = literals_[node.left];
      const int right = node.kind == Kind::Not ? kTrue : literals_[node.right];
      if (left == 0 || right == 0) {
        if (left == 0) {
          stack.push_back(node.left);
        }
        if (right == 0) {
          stack.push_back(node.right);
        }
        continue;
      }
      literals_[id] = node.kind == Kind::Not   ? -left
                      : node.kind == Kind::And ? gates_.conjunction(left, right)
                      : node.kind == Kind::Or
                          ? -gates_.conjunction(-left, -right)
                          : gates_.exclusive(left, right);
      stack.pop_back();
    }
    return literals_[root];
  }

 private:
  const SafetyModel& model_;
  Gates& gates_;
  // 0 for a node not read yet.
  std::vector<int> literals_;
};

std::vector<int> freeLiterals(Gates& gates, size_t count) {
  std::vector<int> literals(count);
  std::generate(literals.begin(), literals.end(),
                [&gates] { return gates.variable(); });
  return literals;
}

// The literals of the start states: known values, and variables otherwise.
std::vector<int> startLiterals(const SafetyModel& model, Gates& gates) {
  std::vector<int> literals;
  for (size_t i = 0; i < model.states.size(); ++i) {
    const auto value = model.startValues.find(i);
    literals.push_back(value == model.startValues.end() ? gates.variable()
                       : value->second                  ? kTrue
                                                        : kFalse);
  }
  Step step(model, gates, literals, {});
  for (const NodeId condition : model.startConditions) {
    gates.clause({step.at(condition)});
  }
  return literals;
}

// The values of all nodes in 64 runs at once.
std::vector<uint64_t> evaluate(const SafetyModel& model, const std::vector<uint64_t>& states,
                               const std::vector<uint64_t>& inputs) {
  std::vector<uint64_t> values(model.nodes.size(), 0);
  for (size_t i = 0; i < states.size(); ++i) {
    values[model.states[i].node] = states[i];
  }
  for (size_t i = 0; i < inputs.size(); ++i) {
    values[model.inputs[i].node] = inputs[i];
  }
  for (size_t id = 0; id < model.nodes.size(); ++id) {
    const auto& node = model.nodes[id];
    switch (node.kind) {
      case Kind::True: values[id] = ~uint64_t{0}; break;
      case Kind::Not: values[id] = ~values[node.left]; break;
      case Kind::And: values[id] = values[node.left] & values[node.right]; break;
      case Kind::Or: values[id] = values[node.left] | values[node.right]; break;
      case Kind::Xor: values[id] = values[node.left] ^ values[node.right]; break;
      default: break;
    }
  }
  return values;
}

using Classes = std::vector<std::vector<size_t>>;

// States that have the same value in every checked step of a simulation. They
// are proposals only, and the same ones in every run of the tool.
Classes simulatedClasses(const SafetyModel& model) {
  std::mt19937_64 random(1);
  std::vector<uint64_t> states;
  for (size_t i = 0; i < model.states.size(); ++i) {
    const auto value = model.startValues.find(i);
    states.push_back(value == model.startValues.end() ? random()
                     : value->second                  ? ~uint64_t{0}
                                                      : 0);
  }
  std::vector<uint64_t> signatures(states.size(), 0);
  for (size_t step = 0; step < model.resetCycles + kSimulatedSteps; ++step) {
    const bool resetting = step < model.resetCycles;
    std::vector<uint64_t> inputs(model.inputs.size());
    std::generate(inputs.begin(), inputs.end(), std::ref(random));
    for (const auto& [input, active] : model.resetInputs) {
      inputs[input] = active == resetting ? ~uint64_t{0} : 0;
    }
    const auto values = evaluate(model, states, inputs);
    for (size_t i = 0; i < states.size(); ++i) {
      if (!resetting) {
        // Two different histories with one signature cost a wrong proposal.
        signatures[i] = (signatures[i] ^ states[i]) * 0x9E3779B97F4A7C15ULL;
        signatures[i] ^= signatures[i] >> 32;
      }
      states[i] = values[model.next[i]];
    }
  }
  std::map<uint64_t, std::vector<size_t>> bySignature;
  for (size_t i = 0; i < states.size(); ++i) {
    bySignature[signatures[i]].push_back(i);
  }
  Classes classes;
  for (auto& [signature, members] : bySignature) {
    if (members.size() > 1) {
      classes.push_back(std::move(members));
    }
  }
  return classes;
}

// The model with a known start value for every register that starts unknown.
// Nothing when there is none, or when a register can lose a value although
// every register it reads gains some: the two runs would not stay related.
std::optional<SafetyModel> startedKnown(const SafetyModel& model) {
  if (2 * model.rails.size() != model.states.size() || !model.startConditions.empty()) {
    return std::nullopt;
  }
  const auto polarity = statePolarity(model);
  if (std::any_of(model.next.begin(), model.next.end(),
                  [&polarity](NodeId next) { return polarity[next] > 1; })) {
    return std::nullopt;
  }
  SafetyModel known = model;
  // What is assumed of the first checked step is about the real run only.
  known.assumesFirstStep = false;
  bool changed = false;
  for (const auto& [one, zero] : model.rails) {
    const auto canBeOne = known.startValues.find(one);
    const auto canBeZero = known.startValues.find(zero);
    if (canBeOne == known.startValues.end() || canBeZero == known.startValues.end() ||
        (!canBeOne->second && !canBeZero->second)) {
      return std::nullopt;
    }
    if (canBeOne->second && canBeZero->second) {
      canBeOne->second = false;
      changed = true;
    }
  }
  return changed ? std::optional<SafetyModel>(std::move(known)) : std::nullopt;
}

// Whether a step keeps every register known when all of them are: its two
// signals stay opposite.
bool staysKnown(const SafetyModel& model, Config::SolverType solverType) {
  Gates gates(solverType);
  std::vector<int> states(model.states.size());
  for (const auto& [one, zero] : model.rails) {
    states[one] = gates.variable();
    states[zero] = -states[one];
  }
  Step step(model, gates, states, freeLiterals(gates, model.inputs.size()));
  const int lost = gates.variable();
  std::vector<int> oneOf{-lost};
  for (const auto& [one, zero] : model.rails) {
    oneOf.push_back(-gates.exclusive(step.at(model.next[one]), step.at(model.next[zero])));
  }
  gates.clause(std::move(oneOf));
  return !gates.satisfiable({lost});
}

// Facts from one run of property directed reachability, with all outputs in one
// goal: N. Een, A. Mishchenko and R. Brayton, "Efficient Implementation of
// Property Directed Reachability" (FMCAD 2011). The clauses it ends with are an
// inductive invariant (section III-C). They are offered like all other facts.
// Empty when the run ends without a proof. `knownStart` is for a model from
// startedKnown.
std::set<StateFact> reachabilityFacts(const SafetyModel& model,
                                      Config::SolverType solverType, bool knownStart) {
  KInductionProblem problem;
  problem.provedFacts = std::make_shared<ProvedFacts>();
  // Only this mode counts all solver work.
  problem.usesDualRailStateEncoding = true;
  problem.initialCondition = BoolExpr::createTrue();
  size_t symbols = 2;
  std::vector<BoolExpr*> values(model.nodes.size(), BoolExpr::createFalse());
  for (const auto& state : model.states) {
    values[state.node] = BoolExpr::Var(symbols++);
  }
  std::vector<bool> copied(model.states.size(), false);
  if (knownStart && staysKnown(model, solverType)) {
    // One signal per register tells the other one.
    for (const auto& [one, zero] : model.rails) {
      values[model.states[zero].node] = BoolExpr::Not(values[model.states[one].node]);
      copied[zero] = true;
    }
  }
  for (const auto& input : model.inputs) {
    problem.inputSymbols.push_back(symbols);
    values[input.node] = BoolExpr::Var(symbols++);
  }
  const auto addState = [&problem](size_t symbol, BoolExpr* next) {
    problem.state0Symbols.push_back(symbol);
    problem.transitions0.emplace_back(symbol, next);
  };
  // One register per step before the first one that is checked. Each is 1 once
  // that many steps are over, and together they stand for the reset window.
  const size_t firstPhase = symbols;
  const size_t phases = model.resetCycles + (model.assumesFirstStep ? 1 : 0);
  const auto over = [firstPhase](size_t steps) {
    return steps == 0 ? BoolExpr::createTrue() : BoolExpr::Var(firstPhase + steps - 1);
  };
  for (size_t steps = 1; steps <= phases; ++steps) {
    problem.initialStateAssignments.emplace_back(symbols, false);
    addState(symbols++, over(steps - 1));
  }
  BoolExpr* resetOver = over(model.resetCycles);
  for (const auto& [input, active] : model.resetInputs) {
    values[model.inputs[input].node] = active ? BoolExpr::Not(resetOver) : resetOver;
  }

  for (size_t id = 0; id < model.nodes.size(); ++id) {
    const auto& node = model.nodes[id];
    BoolExpr* left = values[node.left];
    BoolExpr* right = values[node.right];
    switch (node.kind) {
      case Kind::True: values[id] = BoolExpr::createTrue(); break;
      case Kind::Not: values[id] = BoolExpr::Not(left); break;
      case Kind::And: values[id] = BoolExpr::And(left, right); break;
      case Kind::Or: values[id] = BoolExpr::Or(left, right); break;
      case Kind::Xor: values[id] = BoolExpr::Xor(left, right); break;
      default: break;
    }
  }
  for (size_t i = 0; i < model.states.size(); ++i) {
    if (!copied[i]) {
      addState(i + 2, values[model.next[i]]);
      if (const auto value = model.startValues.find(i); value != model.startValues.end()) {
        problem.initialStateAssignments.emplace_back(i + 2, value->second);
      }
    }
  }
  for (const NodeId condition : model.startConditions) {
    problem.initialCondition = BoolExpr::And(problem.initialCondition, values[condition]);
  }
  BoolExpr* wrong = BoolExpr::createFalse();
  for (const NodeId mismatch : model.mismatch) {
    wrong = BoolExpr::Or(wrong, values[mismatch]);
  }
  problem.bad = BoolExpr::And(over(phases), wrong);
  if (model.assumesFirstStep) {
    // A run with a wrong output in its first checked step does not count.
    BoolExpr* ignored = BoolExpr::Var(symbols);
    problem.bad = BoolExpr::And(problem.bad, BoolExpr::Not(ignored));
    problem.initialStateAssignments.emplace_back(symbols, false);
    addState(symbols++,
             BoolExpr::Or(ignored, BoolExpr::And(BoolExpr::And(resetOver, wrong),
                                                 BoolExpr::Not(over(phases)))));
  }
  problem.property = BoolExpr::Not(problem.bad);
  problem.observedOutputExprs0 = {problem.property};
  problem.observedOutputExprs1 = {BoolExpr::createTrue()};
  problem.initializedStateCount = problem.initialStateAssignments.size();
  problem.totalStateCount = problem.state0Symbols.size();
  for (size_t symbol = 2; symbol < symbols; ++symbol) {
    problem.allSymbols.push_back(symbol);
  }

  SATSolverWrapper::CadicalWorkBudget budget(
      kReachabilityConflictBudget, kReachabilityDecisionBudget, kReachabilityTickBudget);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  // Not the selected solver: the budget needs this one, and nothing it finds is
  // trusted.
  if (PDREngine(problem, Config::SolverType::CADICAL).run(kReachabilityFrames).status !=
      PDRStatus::Equivalent) {
    return {};
  }
  // What the clauses say of the model's own registers in each phase.
  std::set<StateFact> facts;
  for (size_t steps = 0; steps <= phases; ++steps) {
    for (const auto& clause : *problem.provedFacts) {
      StateFact fact;
      bool holds = false;
      for (const auto& [symbol, value] : clause) {
        if (symbol < firstPhase) {
          fact.emplace_back(symbol - 2, value);
        } else {
          holds |= value == (symbol < firstPhase + steps);
        }
      }
      if (!holds) {
        facts.insert(std::move(fact));
      }
    }
  }
  return facts;
}

// Looks for one certificate: over `lookBack` steps, and with `knownStart` for a
// model from startedKnown.
class Search {
 public:
  Search(const SafetyModel& model, Config::SolverType solverType, size_t lookBack,
         bool knownStart)
      : model_(model),
        lookBack_(lookBack),
        knownStart_(knownStart),
        start_(solverType),
        startStates_(startLiterals(model, start_)),
        gates_(solverType),
        proposed_(simulatedClasses(model)) {
    const std::vector<int> firstInputs = freeLiterals(gates_, model.inputs.size());
    for (const auto& [input, active] : model.resetInputs) {
      resetOn_.push_back(active ? firstInputs[input] : -firstInputs[input]);
      resetOff_.push_back(-resetOn_.back());
    }
    states_.push_back(freeLiterals(gates_, model.states.size()));
    for (size_t frame = 0; frame <= lookBack; ++frame) {
      std::vector<int> inputs = firstInputs;
      if (frame != 0) {
        // The step after a checked one is a checked one.
        inputs = freeLiterals(gates_, model.inputs.size());
        for (const auto& [input, active] : model.resetInputs) {
          inputs[input] = active ? kFalse : kTrue;
        }
      }
      Step step(model, gates_, states_.back(), inputs);
      wrong_.push_back(literalsOf(step, model.mismatch));
      if (frame != lookBack) {
        states_.push_back(literalsOf(step, model.next));
      }
    }
    if (knownStart) {
      const std::vector<int> real = freeLiterals(gates_, model.states.size());
      for (size_t i = 0; i < real.size(); ++i) {
        gates_.clause({-states_.front()[i], real[i]});
      }
      Step step(model, gates_, real, firstInputs);
      realWrong_ = literalsOf(step, model.mismatch);
    }
  }

  bool hasStart() { return start_.satisfiable({}); }

  void offer(StateFact fact) { offered_.push_back(add(std::move(fact))); }

  InvariantCertificate run(bool assumesOutputs) {
    InvariantCertificate certificate;
    certificate.assumesOutputs = assumesOutputs;
    certificate.lookBack = lookBack_;
    Candidates kept{offered_, proposed_, {}};
    for (size_t output = 0; assumesOutputs && output < model_.outputs.size(); ++output) {
      kept.outputs.push_back(output);
    }
    // Everything here only drops candidates, so the order does not change what
    // is left at the end.
    size_t checked = 0;
    do {
      dropWhatTheStartBreaks(kept);
      checked = facts_.size();
      dropWhatAStepBreaks(kept);
    } while (dropWhatTheRealRunBreaks(kept) || facts_.size() != checked);
    const auto facts = factsOf(kept);
    if (!assumesOutputs) {
      for (size_t output = 0; output < model_.outputs.size(); ++output) {
        std::vector<int> question = assume(facts, &Fact::holds);
        append(question, resetOff_);
        question.push_back(wrong_.front()[output]);
        if (!gates_.satisfiable(std::move(question))) {
          kept.outputs.push_back(output);
        }
      }
    }
    certificate.outputs = kept.outputs;
    if (!kept.outputs.empty()) {
      explain(facts, certificate);
    }
    if (knownStart_) {
      for (size_t i = 0; i < model_.states.size(); ++i) {
        certificate.knownStart.push_back(model_.startValues.at(i));
      }
    }
    return certificate;
  }

 private:
  struct Fact {
    StateFact literals;
    // Assumed: the fact holds in the first step, and in all steps before the
    // last one.
    int holdsFirst = 0;
    int holds = 0;
    // Assumed: the fact is broken in this step.
    std::vector<int> broken;
  };
  struct Candidates {
    std::vector<size_t> clauses;
    Classes classes;
    std::vector<size_t> outputs;
  };

  static std::vector<int> literalsOf(Step& step, const std::vector<NodeId>& nodes) {
    std::vector<int> literals;
    for (const NodeId node : nodes) {
      literals.push_back(step.at(node));
    }
    return literals;
  }

  static void append(std::vector<int>& to, const std::vector<int>& from) {
    to.insert(to.end(), from.begin(), from.end());
  }

  size_t add(StateFact fact) {
    std::sort(fact.begin(), fact.end());
    fact.erase(std::unique(fact.begin(), fact.end()), fact.end());
    const auto [known, inserted] = known_.emplace(fact, facts_.size());
    if (!inserted) {
      return known->second;
    }
    Fact entry;
    entry.holdsFirst = gates_.variable();
    entry.holds = lookBack_ == 1 ? entry.holdsFirst : gates_.variable();
    for (size_t frame = 0; frame <= lookBack_; ++frame) {
      entry.broken.push_back(gates_.variable());
      std::vector<int> now;
      for (const auto& [state, value] : fact) {
        now.push_back(value ? states_[frame][state] : -states_[frame][state]);
        gates_.clause({-entry.broken.back(), -now.back()});
      }
      if (frame == lookBack_) {
        continue;
      }
      now.push_back(-entry.holds);
      gates_.clause(now);
      if (frame == 0 && entry.holds != entry.holdsFirst) {
        now.back() = -entry.holdsFirst;
        gates_.clause(now);
      }
    }
    entry.literals = std::move(fact);
    facts_.push_back(std::move(entry));
    return facts_.size() - 1;
  }

  // The clauses, and per class that its members equal the first one.
  std::vector<size_t> factsOf(const Candidates& candidates) {
    std::vector<size_t> facts = candidates.clauses;
    for (const auto& members : candidates.classes) {
      for (size_t i = 1; i < members.size(); ++i) {
        facts.push_back(add({{members.front(), true}, {members[i], false}}));
        facts.push_back(add({{members.front(), false}, {members[i], true}}));
      }
    }
    return facts;
  }

  std::vector<int> assume(const std::vector<size_t>& facts, int Fact::*literal) const {
    std::vector<int> literals;
    for (const size_t fact : facts) {
      literals.push_back(facts_[fact].*literal);
    }
    return literals;
  }

  void appendRight(std::vector<int>& to, const std::vector<int>& wrong,
                   const std::vector<size_t>& outputs) const {
    for (const size_t output : outputs) {
      to.push_back(-wrong[output]);
    }
  }

  // True in a run where one of the facts or outputs is wrong in this step.
  std::vector<int> brokenIn(size_t frame, const std::vector<size_t>& facts,
                            const std::vector<size_t>& outputs) const {
    std::vector<int> literals;
    for (const size_t fact : facts) {
      literals.push_back(facts_[fact].broken[frame]);
    }
    for (const size_t output : outputs) {
      literals.push_back(wrong_[frame][output]);
    }
    return literals;
  }

  // Asks for a run in which one of these literals holds.
  bool possible(std::vector<int> question, std::vector<int> oneOf) {
    if (oneOf.empty()) {
      return false;
    }
    question.push_back(gates_.variable());
    oneOf.push_back(-question.back());
    gates_.clause(std::move(oneOf));
    return gates_.satisfiable(std::move(question));
  }

  bool value(size_t frame, size_t state) const { return gates_.value(states_[frame][state]); }

  bool brokenInModel(size_t frame, size_t fact) const {
    const auto& literals = facts_[fact].literals;
    return std::none_of(literals.begin(), literals.end(), [&](const auto& literal) {
      return value(frame, literal.first) == literal.second;
    });
  }

  // Drops what the run just found breaks in this step.
  void drop(Candidates& candidates, size_t frame) {
    std::erase_if(candidates.clauses,
                  [&](size_t fact) { return brokenInModel(frame, fact); });
    std::erase_if(candidates.outputs,
                  [&](size_t output) { return gates_.value(wrong_[frame][output]); });
    Classes classes;
    for (const auto& members : candidates.classes) {
      std::vector<size_t> low;
      std::vector<size_t> high;
      for (const size_t state : members) {
        (value(frame, state) ? high : low).push_back(state);
      }
      for (auto* part : {&low, &high}) {
        if (part->size() > 1) {
          classes.push_back(std::move(*part));
        }
      }
    }
    candidates.classes = std::move(classes);
  }

  // What is known of the first checked step.
  std::vector<int> firstStep() const {
    std::vector<int> literals = resetOff_;
    if (model_.assumesFirstStep) {
      for (const int wrong : wrong_.front()) {
        literals.push_back(-wrong);
      }
    }
    return literals;
  }

  // What holds after 0, 1, 2, ... steps of the reset window, from what holds
  // one step earlier. The rest of the window adds nothing once a step leaves the
  // set as it is.
  void followReset() {
    if (!window_.empty() && windowFacts_ == facts_.size()) {
      return;
    }
    windowFacts_ = facts_.size();
    std::vector<size_t> all;
    std::vector<size_t> atStart;
    for (size_t fact = 0; fact < facts_.size(); ++fact) {
      all.push_back(fact);
      std::vector<int> broken;
      for (const auto& [state, value] : facts_[fact].literals) {
        broken.push_back(value ? -startStates_[state] : startStates_[state]);
      }
      if (!start_.satisfiable(broken)) {
        atStart.push_back(fact);
      }
    }
    window_.assign(1, std::move(atStart));
    steady_ = false;
    while (window_.size() <= model_.resetCycles && !steady_) {
      std::vector<int> question = assume(window_.back(), &Fact::holdsFirst);
      append(question, resetOn_);
      std::vector<size_t> kept = all;
      while (possible(question, brokenIn(1, kept, {}))) {
        std::erase_if(kept, [this](size_t fact) { return brokenInModel(1, fact); });
      }
      window_.push_back(std::move(kept));
      steady_ = window_.back() == window_[window_.size() - 2];
    }
    if (steady_) {
      window_.pop_back();
    }
  }

  // An induction over several steps starts from as many steps.
  void dropWhatTheStartBreaks(Candidates& candidates) {
    for (size_t frame = 0; frame < lookBack_;) {
      auto facts = factsOf(candidates);
      followReset();
      if (frame == 0) {
        const std::set<size_t> given(window_.back().begin(), window_.back().end());
        std::erase_if(facts, [&given](size_t fact) { return given.contains(fact); });
      }
      std::vector<int> question = assume(window_.back(), &Fact::holdsFirst);
      append(question, firstStep());
      const bool assumed = frame == 0 && model_.assumesFirstStep;
      if (possible(std::move(question),
                   brokenIn(frame, facts,
                            assumed ? std::vector<size_t>{} : candidates.outputs))) {
        drop(candidates, frame);
        frame = 0;
      } else {
        ++frame;
      }
    }
  }

  void dropWhatAStepBreaks(Candidates& candidates) {
    while (true) {
      const auto facts = factsOf(candidates);
      std::vector<int> question = assume(facts, &Fact::holds);
      append(question, hypotheses(candidates.outputs));
      if (!possible(std::move(question), brokenIn(lookBack_, facts, candidates.outputs))) {
        return;
      }
      drop(candidates, lookBack_);
    }
  }

  // Returns whether an output was dropped.
  bool dropWhatTheRealRunBreaks(Candidates& candidates) {
    if (!knownStart_ || candidates.outputs.empty()) {
      return false;
    }
    const auto facts = factsOf(candidates);
    std::vector<int> question = assume(facts, &Fact::holdsFirst);
    append(question, realRun(candidates.outputs));
    return std::erase_if(candidates.outputs, [&](size_t output) {
             auto wrong = question;
             wrong.push_back(realWrong_[output]);
             return gates_.satisfiable(std::move(wrong));
           }) != 0;
  }

  // The inputs of a checked step, and right outputs in the steps before the last.
  std::vector<int> hypotheses(const std::vector<size_t>& outputs) const {
    std::vector<int> literals = resetOff_;
    for (size_t frame = 0; frame < lookBack_; ++frame) {
      appendRight(literals, wrong_[frame], outputs);
    }
    return literals;
  }

  std::vector<int> realRun(const std::vector<size_t>& outputs) const {
    std::vector<int> literals = resetOff_;
    appendRight(literals, wrong_.front(), outputs);
    return literals;
  }

  // Adds to `needed` the members of `given` that rule out all of `oneOf`, asking
  // first whether those already needed are enough. Returns the added ones.
  std::vector<size_t> require(const std::vector<size_t>& given, std::set<size_t>& needed,
                              const std::vector<int>& goal, const std::vector<int>& oneOf,
                              int Fact::*literal) {
    if (oneOf.empty()) {
      return {};
    }
    for (const auto& candidates :
         {std::vector<size_t>(needed.begin(), needed.end()), given}) {
      std::vector<int> question = assume(candidates, literal);
      append(question, goal);
      if (possible(std::move(question), oneOf)) {
        continue;
      }
      std::vector<size_t> added;
      for (const size_t fact : candidates) {
        if (gates_.used(facts_[fact].*literal) && needed.insert(fact).second) {
          added.push_back(fact);
        }
      }
      return added;
    }
    throw std::logic_error("Lean export: a certificate lost one of its facts");
  }

  // Adds the facts of `given` that keep all of `needed` up to this step.
  void requireKept(const std::vector<size_t>& given, std::set<size_t>& needed,
                   const std::vector<int>& goal, size_t frame, int Fact::*literal) {
    std::vector<size_t> open(needed.begin(), needed.end());
    while (!open.empty()) {
      open = require(given, needed, goal, brokenIn(frame, open, {}), literal);
    }
  }

  std::vector<StateFact> clausesOf(const std::set<size_t>& needed) const {
    std::vector<StateFact> clauses;
    for (const size_t fact : needed) {
      clauses.push_back(facts_[fact].literals);
    }
    return clauses;
  }

  // Keeps only the facts the proof reads, so the Lean file stays small.
  void explain(const std::vector<size_t>& facts, InvariantCertificate& certificate) {
    const auto& outputs = certificate.outputs;
    const bool assumes = certificate.assumesOutputs;
    const auto kept = assumes ? hypotheses(outputs) : resetOff_;
    std::set<size_t> needed;
    require(facts, needed, kept, brokenIn(assumes ? lookBack_ : 0, {}, outputs), &Fact::holds);
    if (knownStart_) {
      std::vector<int> wrong;
      for (const size_t output : outputs) {
        wrong.push_back(realWrong_[output]);
      }
      require(facts, needed, realRun(outputs), wrong, &Fact::holdsFirst);
    }
    requireKept(facts, needed, kept, lookBack_, &Fact::holds);
    certificate.invariant = clausesOf(needed);

    // Back through the window: what each step needs for the next one.
    const auto& end = window_.back();
    const std::set<size_t> atEnd(end.begin(), end.end());
    std::set<size_t> earlier;
    for (size_t frame = 0; frame < lookBack_; ++frame) {
      std::vector<size_t> open;
      for (const size_t fact : needed) {
        if (frame == 0 && atEnd.contains(fact)) {
          earlier.insert(fact);
        } else {
          open.push_back(fact);
        }
      }
      const bool checked = assumes && !(frame == 0 && model_.assumesFirstStep);
      require(end, earlier, firstStep(),
              brokenIn(frame, open, checked ? outputs : std::vector<size_t>{}),
              &Fact::holdsFirst);
    }
    if (steady_) {
      requireKept(end, earlier, resetOn_, 1, &Fact::holdsFirst);
    }
    certificate.window.assign(window_.size(), {});
    certificate.window.back() = clausesOf(earlier);
    for (size_t step = window_.size() - 1; step-- > 0;) {
      std::set<size_t> before;
      require(window_[step], before, resetOn_,
              brokenIn(1, {earlier.begin(), earlier.end()}, {}), &Fact::holdsFirst);
      certificate.window[step] = clausesOf(before);
      earlier = std::move(before);
    }
  }

  const SafetyModel& model_;
  const size_t lookBack_;
  const bool knownStart_;
  Gates start_;
  std::vector<int> startStates_;
  Gates gates_;
  const Classes proposed_;
  std::vector<size_t> offered_;
  // Literals per step: the states, and one per output that is true when the
  // output is wrong.
  std::vector<std::vector<int>> states_;
  std::vector<std::vector<int>> wrong_;
  // The same for the first step of the real run.
  std::vector<int> realWrong_;
  std::vector<int> resetOn_;
  std::vector<int> resetOff_;
  std::vector<Fact> facts_;
  std::map<StateFact, size_t> known_;
  // What holds after each step of the reset window, for the first
  // `windowFacts_` facts.
  std::vector<std::vector<size_t>> window_;
  bool steady_ = false;
  size_t windowFacts_ = 0;
};

}  // namespace

InvariantCertificate certifyInvariant(
    const SafetyModel& model,
    const std::vector<std::vector<std::pair<size_t, bool>>>& facts,
    Config::SolverType solverType) {
  std::unordered_map<size_t, size_t> indexBySymbol;
  for (size_t i = 0; i < model.states.size(); ++i) {
    indexBySymbol.emplace(model.states[i].symbol, i);
  }
  std::vector<StateFact> offers;
  for (const auto* list : {&model.encodingFacts, &facts}) {
    for (const auto& fact : *list) {
      StateFact indexed;
      for (const auto& [symbol, value] : fact) {
        const auto index = indexBySymbol.find(symbol);
        if (index != indexBySymbol.end()) {
          indexed.emplace_back(index->second, value);
        }
      }
      if (indexed.size() == fact.size()) {
        offers.push_back(std::move(indexed));
      }
    }
  }
  // The values at the start and after a reset, and that a register is known, are
  // not part of what the engines report.
  for (size_t i = 0; i < model.states.size(); ++i) {
    offers.push_back({{i, false}});
    offers.push_back({{i, true}});
  }
  for (const auto& [one, zero] : model.rails) {
    offers.push_back({{one, false}, {zero, false}});
  }

  SATSolverWrapper::CadicalWorkBudget budget(kConflictBudget, kDecisionBudget,
                                             kTickBudget);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  InvariantCertificate best;
  // Returns whether every output is covered.
  const auto attempt = [&](Search& search, bool assumesOutputs) {
    auto certificate = search.run(assumesOutputs);
    if (certificate.outputs.size() > best.outputs.size()) {
      best = std::move(certificate);
    }
    return best.outputs.size() == model.outputs.size();
  };
  const auto offer = [&offers](Search& search) {
    for (const auto& fact : offers) {
      search.offer(fact);
    }
  };
  try {
    {
      Search search(model, solverType, 1, false);
      if (!search.hasStart()) {
        best.stopped = "the model has no start state";
        return best;
      }
      offer(search);
      if (attempt(search, false) || attempt(search, true)) {
        return best;
      }
    }
    const auto known = startedKnown(model);
    const SafetyModel& searched = known.has_value() ? *known : model;
    for (const size_t lookBack : {1, 2, 4}) {
      if (lookBack == 1 ? !known.has_value()
                        : (lookBack + 1) * model.nodes.size() > kUnrolledGates) {
        continue;
      }
      Search search(searched, solverType, lookBack, known.has_value());
      offer(search);
      if (attempt(search, true)) {
        return best;
      }
    }
    const auto found = reachabilityFacts(searched, solverType, known.has_value());
    if (!found.empty()) {
      Search search(searched, solverType, 1, known.has_value());
      offer(search);
      for (const auto& fact : found) {
        search.offer(fact);
      }
      attempt(search, true);
    }
  } catch (const BudgetExhausted& limit) {
    best.stopped = limit.what();
  }
  return best;
}

bool findModelTrace(const SafetyModel& model,
                    const std::vector<std::vector<std::pair<size_t, bool>>>& known,
                    Config::SolverType solverType, ModelTrace& trace) {
  SATSolverWrapper::CadicalWorkBudget budget(kConflictBudget, kDecisionBudget,
                                             kTickBudget);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  Gates gates(solverType);
  std::unordered_map<size_t, size_t> inputBySymbol;
  for (size_t i = 0; i < model.inputs.size(); ++i) {
    inputBySymbol.emplace(model.inputs[i].symbol, i);
  }
  const std::vector<int> start = startLiterals(model, gates);
  std::vector<int> states = start;
  std::vector<std::vector<int>> inputs;
  // Steps and outputs that can be wrong, with their literals.
  std::vector<std::pair<int, std::pair<size_t, size_t>>> wrong;
  const size_t firstChecked = model.resetCycles + (model.assumesFirstStep ? 1 : 0);
  for (size_t step = 0; step < known.size(); ++step) {
    std::vector<int> literals(model.inputs.size(), 0);
    for (const auto& [symbol, value] : known[step]) {
      if (const auto input = inputBySymbol.find(symbol); input != inputBySymbol.end()) {
        literals[input->second] = value ? kTrue : kFalse;
      }
    }
    for (const auto& [input, active] : model.resetInputs) {
      literals[input] = active == (step < model.resetCycles) ? kTrue : kFalse;
    }
    for (int& literal : literals) {
      literal = literal == 0 ? gates.variable() : literal;
    }
    Step current(model, gates, states, literals);
    for (size_t output = 0; output < model.mismatch.size(); ++output) {
      const int literal = step + 1 < firstChecked ? kFalse : current.at(model.mismatch[output]);
      if (step + 1 == firstChecked && model.assumesFirstStep) {
        gates.clause({-literal});
      } else if (step >= firstChecked && literal != kFalse) {
        wrong.push_back({literal, {step, output}});
      }
    }
    std::vector<int> next;
    if (step + 1 < known.size()) {
      for (const NodeId node : model.next) {
        next.push_back(current.at(node));
      }
    }
    states = std::move(next);
    inputs.push_back(std::move(literals));
  }
  const int any = gates.variable();
  std::vector<int> clause{-any};
  for (const auto& [literal, place] : wrong) {
    clause.push_back(literal);
  }
  gates.clause(clause);
  try {
    if (!gates.satisfiable({any})) {
      return false;
    }
  } catch (const BudgetExhausted&) {
    return false;
  }
  trace = {};
  size_t last = 0;
  for (const auto& [literal, place] : wrong) {
    if (gates.value(literal)) {
      last = place.first;
      trace.output = place.second;
      break;
    }
  }
  for (const int literal : start) {
    trace.start.push_back(gates.value(literal));
  }
  for (size_t step = 0; step <= last; ++step) {
    trace.inputs.emplace_back();
    for (const int literal : inputs[step]) {
      trace.inputs.back().push_back(gates.value(literal));
    }
  }
  return true;
}

std::vector<bool> evaluateNodes(const SafetyModel& model,
                                const std::vector<bool>& state,
                                const std::vector<bool>& inputs) {
  const auto words = [](const std::vector<bool>& bits) {
    std::vector<uint64_t> values;
    for (const bool bit : bits) {
      values.push_back(bit ? ~uint64_t{0} : 0);
    }
    return values;
  };
  std::vector<bool> values;
  for (const uint64_t value : evaluate(model, words(state), words(inputs))) {
    values.push_back(value != 0);
  }
  return values;
}

}  // namespace KEPLER_FORMAL::SEC
