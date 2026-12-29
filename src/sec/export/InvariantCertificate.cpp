// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "export/InvariantCertificate.h"

#include <algorithm>
#include <functional>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "../../sat/SATSolverWrapper.h"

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

class Search {
 public:
  Search(const SafetyModel& model, Config::SolverType solverType)
      : model_(model),
        start_(solverType),
        startStates_(startLiterals(model, start_)),
        gates_(solverType),
        states_(freeLiterals(gates_, model.states.size())),
        inputs_(freeLiterals(gates_, model.inputs.size())),
        step_(model, gates_, states_, inputs_) {
    std::vector<int> nextInputs = freeLiterals(gates_, model.inputs.size());
    for (const auto& [input, active] : model.resetInputs) {
      resetOn_.push_back(active ? inputs_[input] : -inputs_[input]);
      resetOff_.push_back(-resetOn_.back());
      // The step after a checked one is a checked one.
      nextInputs[input] = active ? kFalse : kTrue;
    }
    std::vector<int> nextStates;
    for (const NodeId next : model.next) {
      nextStates.push_back(step_.at(next));
    }
    Step following(model, gates_, nextStates, nextInputs);
    for (const NodeId mismatch : model.mismatch) {
      wrong_.push_back(step_.at(mismatch));
      wrongNext_.push_back(following.at(mismatch));
    }
    nextStates_ = std::move(nextStates);
  }

  bool hasStart() { return start_.satisfiable({}); }

  void add(StateFact fact) {
    std::sort(fact.begin(), fact.end());
    fact.erase(std::unique(fact.begin(), fact.end()), fact.end());
    if (!known_.insert(fact).second) {
      return;
    }
    Fact entry;
    entry.holds = gates_.variable();
    entry.brokenNext = gates_.variable();
    std::vector<int> now{-entry.holds};
    for (const auto& [state, value] : fact) {
      now.push_back(value ? states_[state] : -states_[state]);
      const int next = nextStates_[state];
      gates_.clause({-entry.brokenNext, value ? -next : next});
    }
    gates_.clause(now);
    entry.literals = std::move(fact);
    facts_.push_back(std::move(entry));
  }

  InvariantCertificate run() {
    InvariantCertificate certificate;
    std::vector<size_t> all(facts_.size());
    for (size_t i = 0; i < all.size(); ++i) {
      all[i] = i;
    }
    // What holds after 0, 1, 2, ... steps of the reset window, from what holds
    // one step earlier. The rest of the window adds nothing once a step leaves
    // the set as it is.
    std::vector<std::vector<size_t>> window{holdingAtStart(all)};
    bool steady = false;
    while (window.size() <= model_.resetCycles && !steady) {
      window.push_back(keptByStep(window.back(), all, resetOn_));
      steady = window.back() == window[window.size() - 2];
    }
    if (steady) {
      window.pop_back();
    }
    // The first checked step.
    std::vector<size_t> first = window.back();
    if (model_.assumesFirstStep) {
      first = holdingWith(window.back(), all);
    }

    Outcome outcome = close(first, window.back(), false);
    if (outcome.outputs.size() != model_.outputs.size()) {
      Outcome stronger = close(first, window.back(), true);
      if (stronger.outputs.size() > outcome.outputs.size()) {
        outcome = std::move(stronger);
      }
    }
    certificate.assumesOutputs = outcome.assumesOutputs;
    certificate.outputs = outcome.outputs;
    if (outcome.outputs.empty()) {
      return certificate;
    }
    explain(outcome, window, steady, certificate);
    return certificate;
  }

 private:
  struct Fact {
    StateFact literals;
    // Assumed: the fact holds in the current step.
    int holds = 0;
    // Assumed: the fact is broken in the next step.
    int brokenNext = 0;
  };
  struct Outcome {
    std::vector<size_t> facts;
    std::vector<size_t> outputs;
    bool assumesOutputs = false;
  };

  std::vector<int> assume(const std::vector<size_t>& facts) const {
    std::vector<int> literals;
    for (const size_t fact : facts) {
      literals.push_back(facts_[fact].holds);
    }
    return literals;
  }

  static void append(std::vector<int>& to, const std::vector<int>& from) {
    to.insert(to.end(), from.begin(), from.end());
  }

  std::vector<size_t> holdingAtStart(const std::vector<size_t>& facts) {
    std::vector<size_t> holding;
    for (const size_t fact : facts) {
      std::vector<int> broken;
      for (const auto& [state, value] : facts_[fact].literals) {
        broken.push_back(value ? -startStates_[state] : startStates_[state]);
      }
      if (!start_.satisfiable(broken)) {
        holding.push_back(fact);
      }
    }
    return holding;
  }

  // Which of `facts` hold in every step where `given` holds and the outputs are
  // right.
  std::vector<size_t> holdingWith(const std::vector<size_t>& given,
                                  const std::vector<size_t>& facts) {
    const std::set<size_t> already(given.begin(), given.end());
    std::vector<size_t> holding;
    for (const size_t fact : facts) {
      if (already.contains(fact) || !gates_.satisfiable(brokenNow(given, fact))) {
        holding.push_back(fact);
      }
    }
    return holding;
  }

  std::vector<int> brokenNow(const std::vector<size_t>& given, size_t fact) const {
    std::vector<int> question = assume(given);
    append(question, resetOff_);
    for (const int wrong : wrong_) {
      question.push_back(-wrong);
    }
    for (const auto& [state, value] : facts_[fact].literals) {
      question.push_back(value ? -states_[state] : states_[state]);
    }
    return question;
  }

  // Which of `facts` hold after one step from a state where `given` holds.
  std::vector<size_t> keptByStep(const std::vector<size_t>& given,
                                 std::vector<size_t> facts,
                                 const std::vector<int>& inputs) {
    std::vector<int> question = assume(given);
    append(question, inputs);
    while (!facts.empty() && breaks(question, facts, {})) {
      std::erase_if(facts, [this](size_t fact) { return brokenInModel(fact); });
    }
    return facts;
  }

  // Asks for a step after which one of the facts or outputs is wrong.
  bool breaks(std::vector<int> question, const std::vector<size_t>& facts,
              const std::vector<size_t>& outputs) {
    const int any = gates_.variable();
    std::vector<int> clause{-any};
    for (const size_t fact : facts) {
      clause.push_back(facts_[fact].brokenNext);
    }
    for (const size_t output : outputs) {
      clause.push_back(wrongNext_[output]);
    }
    gates_.clause(clause);
    question.push_back(any);
    const bool found = gates_.satisfiable(std::move(question));
    return found;
  }

  bool brokenInModel(size_t fact) const {
    return std::none_of(facts_[fact].literals.begin(), facts_[fact].literals.end(),
                        [this](const auto& literal) {
                          return gates_.value(nextStates_[literal.first]) ==
                                 literal.second;
                        });
  }

  // Drops facts, and with `assumesOutputs` outputs, until one step keeps the
  // rest.
  Outcome close(std::vector<size_t> facts, const std::vector<size_t>& atStart,
                bool assumesOutputs) {
    Outcome outcome;
    outcome.assumesOutputs = assumesOutputs;
    std::vector<size_t> outputs;
    if (assumesOutputs) {
      for (size_t output = 0; output < wrong_.size(); ++output) {
        std::vector<int> question = assume(atStart);
        append(question, resetOff_);
        question.push_back(wrong_[output]);
        if (model_.assumesFirstStep || !gates_.satisfiable(question)) {
          outputs.push_back(output);
        }
      }
    }
    while (true) {
      std::vector<int> question = assume(facts);
      append(question, resetOff_);
      for (const size_t output : outputs) {
        question.push_back(-wrong_[output]);
      }
      if ((facts.empty() && outputs.empty()) ||
          !breaks(std::move(question), facts, outputs)) {
        break;
      }
      std::erase_if(facts, [this](size_t fact) { return brokenInModel(fact); });
      std::erase_if(outputs, [this](size_t output) {
        return gates_.value(wrongNext_[output]);
      });
    }
    if (!assumesOutputs) {
      for (size_t output = 0; output < wrong_.size(); ++output) {
        std::vector<int> question = assume(facts);
        append(question, resetOff_);
        question.push_back(wrong_[output]);
        if (!gates_.satisfiable(question)) {
          outputs.push_back(output);
        }
      }
    }
    outcome.facts = std::move(facts);
    outcome.outputs = std::move(outputs);
    return outcome;
  }

  // Adds to `needed` the members of `given` that make the question
  // unanswerable, asking first whether those already needed are enough.
  // Returns the added ones.
  std::vector<size_t> require(const std::vector<size_t>& given,
                              std::set<size_t>& needed, std::vector<int> goal) {
    for (const auto& candidates :
         {std::vector<size_t>(needed.begin(), needed.end()), given}) {
      std::vector<int> question = assume(candidates);
      append(question, goal);
      if (gates_.satisfiable(std::move(question))) {
        continue;
      }
      std::vector<size_t> added;
      for (const size_t fact : candidates) {
        if (gates_.used(facts_[fact].holds) && needed.insert(fact).second) {
          added.push_back(fact);
        }
      }
      return added;
    }
    throw std::logic_error("Lean export: a certificate lost one of its facts");
  }

  std::vector<StateFact> factsOf(const std::set<size_t>& needed) const {
    std::vector<StateFact> facts;
    for (const size_t fact : needed) {
      facts.push_back(facts_[fact].literals);
    }
    return facts;
  }

  // Keeps only the facts the proof reads, so the Lean file stays small.
  void explain(const Outcome& outcome,
               const std::vector<std::vector<size_t>>& window, bool steady,
               InvariantCertificate& certificate) {
    std::vector<int> hypotheses = resetOff_;
    if (outcome.assumesOutputs) {
      for (const size_t output : outcome.outputs) {
        hypotheses.push_back(-wrong_[output]);
      }
    }
    // The facts of `given` that one step needs to keep all of `needed`.
    const auto closeNeeded = [this](const std::vector<size_t>& given,
                                    std::set<size_t>& needed,
                                    const std::vector<int>& inputs) {
      std::vector<size_t> open(needed.begin(), needed.end());
      while (!open.empty()) {
        std::vector<int> goal = inputs;
        goal.push_back(facts_[open.back()].brokenNext);
        open.pop_back();
        const auto added = require(given, needed, std::move(goal));
        open.insert(open.end(), added.begin(), added.end());
      }
    };
    std::set<size_t> needed;
    for (const size_t output : outcome.outputs) {
      std::vector<int> goal = hypotheses;
      goal.push_back(outcome.assumesOutputs ? wrongNext_[output] : wrong_[output]);
      require(outcome.facts, needed, std::move(goal));
    }
    closeNeeded(outcome.facts, needed, hypotheses);
    certificate.invariant = factsOf(needed);

    // Back through the window: what each step needs for the next one.
    std::set<size_t> earlier;
    const std::set<size_t> last(window.back().begin(), window.back().end());
    for (const size_t fact : needed) {
      if (last.contains(fact)) {
        earlier.insert(fact);
      } else {
        require(window.back(), earlier, brokenNow({}, fact));
      }
    }
    if (outcome.assumesOutputs && !model_.assumesFirstStep) {
      for (const size_t output : outcome.outputs) {
        std::vector<int> goal = resetOff_;
        goal.push_back(wrong_[output]);
        require(window.back(), earlier, std::move(goal));
      }
    }
    if (steady) {
      closeNeeded(window.back(), earlier, resetOn_);
    }
    certificate.window.assign(window.size(), {});
    certificate.window.back() = factsOf(earlier);
    for (size_t step = window.size() - 1; step-- > 0;) {
      std::set<size_t> before;
      for (const size_t fact : earlier) {
        std::vector<int> goal = resetOn_;
        goal.push_back(facts_[fact].brokenNext);
        require(window[step], before, std::move(goal));
      }
      certificate.window[step] = factsOf(before);
      earlier = std::move(before);
    }
  }

  const SafetyModel& model_;
  Gates start_;
  std::vector<int> startStates_;
  Gates gates_;
  std::vector<int> states_;
  std::vector<int> inputs_;
  Step step_;
  std::vector<int> nextStates_;
  std::vector<int> wrong_;
  std::vector<int> wrongNext_;
  std::vector<int> resetOn_;
  std::vector<int> resetOff_;
  std::vector<Fact> facts_;
  std::set<StateFact> known_;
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
  SATSolverWrapper::CadicalWorkBudget budget(kConflictBudget, kDecisionBudget,
                                             kTickBudget);
  SATSolverWrapper::ScopedCadicalWorkBudget budgetScope(budget);
  try {
    Search search(model, solverType);
    if (!search.hasStart()) {
      InvariantCertificate none;
      none.stopped = "the model has no start state";
      return none;
    }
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
          search.add(std::move(indexed));
        }
      }
    }
    // The values at the start and after a reset are not part of what the engines
    // report.
    for (size_t i = 0; i < model.states.size(); ++i) {
      search.add({{i, false}});
      search.add({{i, true}});
    }
    return search.run();
  } catch (const BudgetExhausted& limit) {
    InvariantCertificate none;
    none.stopped = limit.what();
    return none;
  }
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
  std::vector<bool> values(model.nodes.size(), false);
  for (size_t i = 0; i < state.size(); ++i) {
    values[model.states[i].node] = state[i];
  }
  for (size_t i = 0; i < inputs.size(); ++i) {
    values[model.inputs[i].node] = inputs[i];
  }
  for (size_t id = 0; id < model.nodes.size(); ++id) {
    const auto& node = model.nodes[id];
    switch (node.kind) {
      case Kind::True: values[id] = true; break;
      case Kind::Not: values[id] = !values[node.left]; break;
      case Kind::And: values[id] = values[node.left] && values[node.right]; break;
      case Kind::Or: values[id] = values[node.left] || values[node.right]; break;
      case Kind::Xor: values[id] = values[node.left] != values[node.right]; break;
      default: break;
    }
  }
  return values;
}

}  // namespace KEPLER_FORMAL::SEC
