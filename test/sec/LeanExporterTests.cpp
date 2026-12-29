// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <string>
#include <vector>

#include "BoolExpr.h"
#include "BoolExprCache.h"
#include "export/InvariantCertificate.h"
#include "export/LeanExporter.h"
#include "export/SafetyModel.h"
#include "kinduction/KInductionProblem.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using Facts = std::vector<std::vector<std::pair<size_t, bool>>>;

BoolExpr* var(size_t symbol) { return BoolExpr::Var(symbol); }

// All value lists of `count` bits.
std::vector<std::vector<bool>> allValues(size_t count) {
  std::vector<std::vector<bool>> lists;
  for (size_t code = 0; code < (size_t{1} << count); ++code) {
    std::vector<bool> values;
    for (size_t bit = 0; bit < count; ++bit) {
      values.push_back(((code >> bit) & 1) != 0);
    }
    lists.push_back(std::move(values));
  }
  return lists;
}

class LeanExporterTests : public ::testing::Test {
 protected:
  void SetUp() override {
    directory_ = std::filesystem::temp_directory_path() /
                 ("kepler_lean_" + std::to_string(std::chrono::steady_clock::now()
                                                      .time_since_epoch()
                                                      .count()));
  }
  void TearDown() override {
    std::filesystem::remove_all(directory_);
    BoolExprCache::destroy();
  }

  // Two registers per design (2, 3 and 4, 5) that delay input 6 by two steps.
  // Output 0 compares the last ones, output 1 the first ones.
  static KInductionProblem delayPair() {
    KInductionProblem problem;
    problem.state0Symbols = {2, 3};
    problem.state1Symbols = {4, 5};
    problem.inputSymbols = {6};
    problem.environmentInputNames = {"d"};
    problem.allSymbols = {2, 3, 4, 5, 6};
    problem.transitions0 = {{2, var(6)}, {3, var(2)}};
    problem.transitions1 = {{4, var(6)}, {5, var(4)}};
    problem.initialStateAssignments = {{2, false}, {3, false}, {4, false}, {5, false}};
    problem.initialCondition = BoolExpr::createTrue();
    problem.initializedStateCount = problem.totalStateCount = 4;
    problem.observedOutputNames = {"late", "early"};
    problem.observedOutputExprs0 = {var(3), var(2)};
    problem.observedOutputExprs1 = {var(5), var(4)};
    problem.property = BoolExpr::And(BoolExpr::Not(BoolExpr::Xor(var(3), var(5))),
                                     BoolExpr::Not(BoolExpr::Xor(var(2), var(4))));
    problem.bad = BoolExpr::Not(problem.property);
    return problem;
  }

  static Facts equal(size_t a, size_t b) {
    return {{{a, true}, {b, false}}, {{a, false}, {b, true}}};
  }

  static bool holds(const std::vector<StateFact>& facts, const std::vector<bool>& state) {
    return std::all_of(facts.begin(), facts.end(), [&state](const StateFact& fact) {
      return std::any_of(fact.begin(), fact.end(), [&state](const auto& literal) {
        return state[literal.first] == literal.second;
      });
    });
  }

  // Two signals per register, all of them true at the start: register 2, 3 is e,
  // design 0 has registers 4, 5 and 6, 7, design 1 has 8, 9 and 10, 11. Both
  // delay input 12 by two steps, but design 0 passes it through gates that lose
  // it while e is unknown. Input 13 clears e.
  static KInductionProblem unknownPair() {
    using Rails = std::pair<BoolExpr*, BoolExpr*>;
    const auto rails = [](size_t symbol) { return Rails{var(symbol), var(symbol + 1)}; };
    const auto input = [](size_t symbol) { return Rails{var(symbol), BoolExpr::Not(var(symbol))}; };
    const auto inverted = [](const Rails& a) { return Rails{a.second, a.first}; };
    const auto both = [](const Rails& a, const Rails& b) {
      return Rails{BoolExpr::And(a.first, b.first), BoolExpr::Or(a.second, b.second)};
    };
    const auto either = [](const Rails& a, const Rails& b) {
      return Rails{BoolExpr::Or(a.first, b.first), BoolExpr::And(a.second, b.second)};
    };
    const Rails e = rails(2);
    const Rails d = input(12);
    const Rails once = either(both(e, d), both(inverted(e), d));
    const Rails twice = both(either(e, once), either(inverted(e), once));

    KInductionProblem problem;
    problem.usesDualRailStateEncoding = true;
    problem.inputSymbols = {12, 13};
    problem.environmentInputNames = {"d", "clear"};
    problem.state0Symbols = {2, 3, 4, 5, 6, 7};
    problem.state1Symbols = {8, 9, 10, 11};
    const auto next = [](auto& transitions, size_t symbol, const Rails& value) {
      transitions.emplace_back(symbol, value.first);
      transitions.emplace_back(symbol + 1, value.second);
    };
    next(problem.transitions0, 2, both(e, input(13)));
    next(problem.transitions0, 4, twice);
    next(problem.transitions0, 6, rails(4));
    next(problem.transitions1, 8, d);
    next(problem.transitions1, 10, rails(8));
    for (size_t symbol = 2; symbol < 14; ++symbol) {
      problem.allSymbols.push_back(symbol);
      if (symbol < 12) {
        problem.initialStateAssignments.emplace_back(symbol, true);
        if (symbol % 2 == 0) {
          problem.dualRailStatePairs.push_back({symbol, symbol + 1});
        }
      }
    }
    problem.initialCondition = BoolExpr::createTrue();
    problem.initializedStateCount = problem.totalStateCount = 10;
    // Wrong: one design has a certain 1, the other one a certain 0.
    const auto opposite = [](const Rails& a, const Rails& b) {
      return BoolExpr::And(BoolExpr::And(a.first, BoolExpr::Not(a.second)),
                           BoolExpr::And(b.second, BoolExpr::Not(b.first)));
    };
    problem.bad = BoolExpr::Or(opposite(rails(6), rails(10)), opposite(rails(10), rails(6)));
    problem.property = BoolExpr::Not(problem.bad);
    problem.observedOutputNames = {"y"};
    problem.observedOutputExprs0 = {problem.property};
    problem.observedOutputExprs1 = {BoolExpr::createTrue()};
    return problem;
  }

  // Two registers take opposite values from input 20 on and travel through this
  // many stages. The output is wrong when both are 1 at the end.
  static KInductionProblem oppositePair(size_t stages) {
    KInductionProblem problem;
    problem.inputSymbols = {20};
    problem.environmentInputNames = {"d"};
    BoolExpr* first = var(20);
    BoolExpr* second = BoolExpr::Not(var(20));
    const auto add = [&problem](size_t symbol, BoolExpr* next) {
      problem.state0Symbols.push_back(symbol);
      problem.allSymbols.push_back(symbol);
      problem.transitions0.emplace_back(symbol, next);
      problem.initialStateAssignments.emplace_back(symbol, false);
    };
    for (size_t stage = 0; stage < stages; ++stage) {
      const size_t symbol = 2 + 2 * stage;
      add(symbol, first);
      add(symbol + 1, second);
      first = var(symbol);
      second = var(symbol + 1);
    }
    add(19, BoolExpr::And(first, second));
    problem.allSymbols.push_back(20);
    problem.initialCondition = BoolExpr::createTrue();
    problem.initializedStateCount = problem.totalStateCount = 2 * stages + 1;
    problem.observedOutputNames = {"both"};
    problem.observedOutputExprs0 = {BoolExpr::Not(var(19))};
    problem.observedOutputExprs1 = {BoolExpr::createTrue()};
    problem.property = BoolExpr::Not(var(19));
    problem.bad = var(19);
    return problem;
  }

  // Checks what a certificate says by trying every state and input, without a
  // solver and without the search that made it.
  static void expectValid(const SafetyModel& model, const InvariantCertificate& certificate) {
    const auto states = allValues(model.states.size());
    const auto inputs = allValues(model.inputs.size());
    const bool second = !certificate.knownStart.empty();
    const bool given = model.assumesFirstStep && !second;
    const auto next = [&model](const std::vector<bool>& nodes) {
      std::vector<bool> state;
      for (const auto node : model.next) {
        state.push_back(nodes[node]);
      }
      return state;
    };
    const auto wrong = [&](const std::vector<bool>& nodes, bool any) {
      for (size_t output = 0; output < model.outputs.size(); ++output) {
        const bool covered = std::binary_search(certificate.outputs.begin(),
                                                certificate.outputs.end(), output);
        if (nodes[model.mismatch[output]] && (any || covered)) {
          return true;
        }
      }
      return false;
    };
    const auto resets = [&model](const std::vector<bool>& input, bool on) {
      return std::all_of(model.resetInputs.begin(), model.resetInputs.end(),
                         [&](const auto& reset) {
                           return input[reset.first] == (reset.second == on);
                         });
    };
    const auto starts = [&model](const std::vector<bool>& state) {
      const auto nodes = evaluateNodes(model, state, std::vector<bool>(model.inputs.size()));
      return std::all_of(model.startValues.begin(), model.startValues.end(),
                         [&state](const auto& value) {
                           return state[value.first] == value.second;
                         }) &&
             std::all_of(model.startConditions.begin(), model.startConditions.end(),
                         [&nodes](size_t node) { return nodes[node]; });
    };
    // Whether the invariant holds, with right outputs where it relies on them.
    const auto good = [&](const std::vector<bool>& state, const std::vector<bool>& nodes) {
      return holds(certificate.invariant, state) &&
             !(certificate.assumesOutputs && wrong(nodes, false));
    };
    // Follows every run of `left` more checked steps. `before` counts the good
    // steps in a row; `first` tells that the run began at the end of the window.
    const std::function<void(const std::vector<bool>&, size_t, size_t, bool)> follow =
        [&](const std::vector<bool>& state, size_t before, size_t left, bool first) {
          for (const auto& input : inputs) {
            const auto nodes = evaluateNodes(model, state, input);
            if (!resets(input, false)) {
              continue;
            }
            if (first && given && left == certificate.lookBack - 1 && wrong(nodes, true)) {
              continue;
            }
            const bool now = good(state, nodes);
            if (first || before == certificate.lookBack) {
              EXPECT_TRUE(now);
            }
            if (now) {
              EXPECT_FALSE(wrong(nodes, false));
            }
            if (left != 0 && now) {
              follow(next(nodes), before + 1, left - 1, first);
            }
          }
        };
    ASSERT_FALSE(certificate.window.empty());
    ASSERT_LE(certificate.window.size(), model.resetCycles + 1);
    if (second) {
      EXPECT_TRUE(holds(certificate.window.front(), certificate.knownStart));
    }
    const auto allows = [](const std::vector<bool>& real, const std::vector<bool>& copy) {
      for (size_t i = 0; i < real.size(); ++i) {
        if (copy[i] && !real[i]) {
          return false;
        }
      }
      return true;
    };
    for (const auto& state : states) {
      if (starts(state)) {
        EXPECT_TRUE(second ? allows(state, certificate.knownStart)
                           : holds(certificate.window.front(), state));
      }
      for (const auto& input : inputs) {
        const auto after = next(evaluateNodes(model, state, input));
        if (second) {
          // One value less in the first run is never one more after the step.
          for (size_t i = 0; i < state.size(); ++i) {
            auto less = state;
            less[i] = false;
            EXPECT_TRUE(allows(after, next(evaluateNodes(model, less, input))));
          }
        }
        if (resets(input, true)) {
          for (size_t k = 0; k < model.resetCycles; ++k) {
            const size_t from = std::min(k, certificate.window.size() - 1);
            const size_t to = std::min(k + 1, certificate.window.size() - 1);
            if (holds(certificate.window[from], state)) {
              EXPECT_TRUE(holds(certificate.window[to], after));
            }
          }
        }
        if (second && resets(input, false) && good(state, evaluateNodes(model, state, input))) {
          for (const auto& real : states) {
            if (allows(real, state)) {
              EXPECT_FALSE(wrong(evaluateNodes(model, real, input), false));
            }
          }
        }
      }
      if (holds(certificate.window.back(), state)) {
        follow(state, 0, certificate.lookBack - 1, true);
      }
      follow(state, 0, certificate.lookBack, false);
    }
  }

  static InvariantCertificate certify(const SafetyModel& model, const Facts& facts) {
    auto certificate = certifyInvariant(model, facts, Config::SolverType::CADICAL);
    if (!certificate.outputs.empty()) {
      expectValid(model, certificate);
    }
    return certificate;
  }

  std::string read(const char* name) const {
    std::ifstream file(directory_ / name);
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
  }

  std::filesystem::path directory_;
};

TEST_F(LeanExporterTests, FactsThatOneStepKeepsCoverTheOutputs) {
  const auto model = buildSafetyModel(delayPair());
  Facts facts = equal(2, 4);
  const Facts late = equal(3, 5);
  facts.insert(facts.end(), late.begin(), late.end());
  const auto certificate = certify(model, facts);
  EXPECT_EQ(certificate.outputs, std::vector<size_t>({0, 1}));
  EXPECT_FALSE(certificate.assumesOutputs);
  EXPECT_EQ(certificate.invariant.size(), 4u);
}

TEST_F(LeanExporterTests, EqualRegistersAreFoundWithoutFacts) {
  const auto certificate = certify(buildSafetyModel(delayPair()), {});
  EXPECT_EQ(certificate.outputs, std::vector<size_t>({0, 1}));
  EXPECT_FALSE(certificate.assumesOutputs);
  EXPECT_EQ(certificate.invariant.size(), 4u);
}

TEST_F(LeanExporterTests, RightOutputsCanBeTheirOwnInvariant) {
  auto problem = delayPair();
  // Design 1 stores the inverted values, so no two registers are equal.
  problem.transitions1 = {{4, BoolExpr::Not(var(6))}, {5, var(4)}};
  problem.initialStateAssignments = {{2, false}, {3, false}, {4, true}, {5, true}};
  problem.observedOutputExprs1 = {BoolExpr::Not(var(5)), BoolExpr::Not(var(4))};
  const auto certificate = certify(buildSafetyModel(problem), {});
  EXPECT_EQ(certificate.outputs, std::vector<size_t>({0, 1}));
  EXPECT_TRUE(certificate.assumesOutputs);
  EXPECT_TRUE(certificate.invariant.empty());
}

TEST_F(LeanExporterTests, WrongFactsAreDropped) {
  Facts facts = {{{2, false}}, {{3, true}}, {{99, true}}};
  for (const auto& fact : equal(2, 4)) {
    facts.push_back(fact);
  }
  const auto certificate = certify(buildSafetyModel(delayPair()), facts);
  EXPECT_EQ(certificate.outputs, std::vector<size_t>({0, 1}));
  for (const auto& fact : certificate.invariant) {
    EXPECT_EQ(fact.size(), 2u);
  }
}

TEST_F(LeanExporterTests, AnOutputThatCanBeWrongIsNotCovered) {
  auto problem = delayPair();
  // Design 1 loses the value on its way to the late output.
  problem.transitions1 = {{4, var(6)}, {5, BoolExpr::Not(var(4))}};
  const auto model = buildSafetyModel(problem);
  Facts facts = equal(2, 4);
  const Facts late = equal(3, 5);
  facts.insert(facts.end(), late.begin(), late.end());
  EXPECT_EQ(certify(model, facts).outputs, std::vector<size_t>({1}));
}

TEST_F(LeanExporterTests, ResetWindowGivesTheFactsOfTheFirstCheckedStep) {
  for (const size_t cycles : {1, 2, 5}) {
    auto problem = delayPair();
    // Input 7 clears all registers, whose start values are open.
    problem.inputSymbols = {6, 7};
    problem.environmentInputNames = {"d", "rst"};
    problem.allSymbols.push_back(7);
    const auto cleared = [](size_t source) {
      return BoolExpr::And(BoolExpr::Not(var(7)), var(source));
    };
    problem.transitions0 = {{2, cleared(6)}, {3, cleared(2)}};
    problem.transitions1 = {{4, cleared(6)}, {5, cleared(4)}};
    problem.initialStateAssignments.clear();
    problem.initialCondition = nullptr;
    problem.initializedStateCount = 0;
    problem.resetBootstrapInputs = {{7, true}};
    problem.resetBootstrapCycles = cycles;
    problem.bootstrapStateAssignments = {{2, false}, {3, false}, {4, false}, {5, false}};
    const auto model = buildSafetyModel(problem);
    ASSERT_EQ(model.resetCycles, cycles);
    const auto certificate = certify(model, {});
    EXPECT_EQ(certificate.outputs, std::vector<size_t>({0, 1})) << cycles;
    EXPECT_TRUE(certificate.window.front().empty()) << cycles;
  }
}

TEST_F(LeanExporterTests, FreeStartAssumesTheFirstStepOnly) {
  auto problem = delayPair();
  problem.initialStateAssignments.clear();
  problem.initialCondition = nullptr;
  problem.initializedStateCount = 0;
  const auto model = buildSafetyModel(problem);
  EXPECT_TRUE(model.assumesFirstStep);
  EXPECT_EQ(certify(model, {}).outputs, std::vector<size_t>({0, 1}));
}

TEST_F(LeanExporterTests, SecondRunStartsKnown) {
  const auto problem = unknownPair();
  const auto model = buildSafetyModel(problem);
  const auto certificate = certify(model, {});
  EXPECT_EQ(certificate.outputs, std::vector<size_t>({0}));
  EXPECT_EQ(certificate.lookBack, 1u);
  ASSERT_EQ(certificate.knownStart.size(), 10u);
  for (size_t i = 0; i < 10; i += 2) {
    EXPECT_NE(certificate.knownStart[i], certificate.knownStart[i + 1]);
  }
  const LeanExport lean(directory_, problem, {}, Config::SolverType::CADICAL);
  EXPECT_EQ(lean.writeProof({}).find("proof of 1 of 1 outputs"), 0u);
  // The claim is about every run of the model; the known values are not in it.
  EXPECT_EQ(read("Model.lean").find("t0"), std::string::npos);
  EXPECT_NE(read("Proof.lean").find("theorem covers_step"), std::string::npos);
  EXPECT_NE(read("Proof.lean").find("theorem safe : Safe"), std::string::npos);
}

TEST_F(LeanExporterTests, SecondRunDoesNotHideAWrongOutput) {
  auto problem = unknownPair();
  // Design 1 now delays the inverted input.
  std::swap(problem.transitions1[0].second, problem.transitions1[1].second);
  EXPECT_TRUE(certify(buildSafetyModel(problem), {}).outputs.empty());
}

TEST_F(LeanExporterTests, SecondRunNeedsLogicThatOnlyGains) {
  auto problem = unknownPair();
  // e can now lose the value 1 because it gains the value 0.
  problem.transitions0[0].second = BoolExpr::Not(var(3));
  EXPECT_TRUE(certify(buildSafetyModel(problem), {}).knownStart.empty());
}

TEST_F(LeanExporterTests, FactsMayRelyOnSeveralStepsBefore) {
  for (const auto& [stages, lookBack] : std::vector<std::pair<size_t, size_t>>{{1, 2}, {3, 4}}) {
    const auto problem = oppositePair(stages);
    const auto certificate = certify(buildSafetyModel(problem), {});
    EXPECT_EQ(certificate.outputs, std::vector<size_t>({0})) << stages;
    EXPECT_EQ(certificate.lookBack, lookBack);
    const LeanExport lean(directory_, problem, {}, Config::SolverType::CADICAL);
    EXPECT_EQ(lean.writeProof({}).find("proof of 1 of 1 outputs"), 0u);
    EXPECT_NE(read("Proof.lean").find("theorem first" + std::to_string(lookBack - 1)),
              std::string::npos);
    EXPECT_EQ(read("Proof.lean").find("covers_step"), std::string::npos);
  }
  // Four steps are the most that is tried.
  EXPECT_TRUE(certify(buildSafetyModel(oppositePair(4)), {}).outputs.empty());
}

TEST_F(LeanExporterTests, FilesFollowTheResult) {
  auto problem = delayPair();
  {
    LeanExport lean(directory_, problem, {{2, "design 0: first\nregister"}},
                    Config::SolverType::CADICAL);
    EXPECT_NE(read("Model.lean").find("def Safe : Prop"), std::string::npos);
    // A name stays on its comment line.
    EXPECT_NE(read("Model.lean").find("-- design 0: first register\n"), std::string::npos);
    EXPECT_EQ(lean.writeProof({}).find("proof of 2 of 2 outputs"), 0u);
    EXPECT_NE(read("Proof.lean").find("theorem safe : Safe"), std::string::npos);
    EXPECT_EQ(read("Proof.lean").find("sorry"), std::string::npos);
    EXPECT_NE(read("lakefile.toml").find("\"Proof\""), std::string::npos);
  }
  // The same folder again, for a design that differs.
  problem.transitions1 = {{4, var(6)}, {5, BoolExpr::Not(var(4))}};
  LeanExport lean(directory_, problem, {}, Config::SolverType::CADICAL);
  EXPECT_FALSE(std::filesystem::exists(directory_ / "Proof.lean"));
  EXPECT_EQ(read("lakefile.toml").find("\"Proof\""), std::string::npos);
  // A partial proof does not claim the whole.
  EXPECT_NE(lean.writeProof({}).find("no certificate for late"), std::string::npos);
  EXPECT_EQ(read("Proof.lean").find("theorem safe : Safe"), std::string::npos);
  EXPECT_NE(read("Proof.lean").find("theorem safe_covered"), std::string::npos);
  EXPECT_EQ(lean.writeCounterexample({{{6, true}}, {{6, false}}}),
            "counterexample after 1 steps");
  EXPECT_NE(read("Counterexample.lean").find("theorem not_safe : ¬ Safe"), std::string::npos);
}

TEST_F(LeanExporterTests, PartialClaimAssumesAllOutputsInTheFirstStep) {
  auto problem = delayPair();
  problem.initialStateAssignments.clear();
  problem.initialCondition = nullptr;
  problem.initializedStateCount = 0;
  problem.transitions1 = {{4, var(6)}, {5, BoolExpr::Not(var(4))}};
  const LeanExport lean(directory_, problem, {}, Config::SolverType::CADICAL);
  EXPECT_EQ(lean.writeProof({}).find("proof of 1 of 2 outputs"), 0u);
  EXPECT_NE(read("Proof.lean")
                .find("    anyWrong (mismatch (run s ins 0) (ins 0)) = false →\n"
                      "    ∀ n, 0 < n → covered (mismatch (run s ins n) (ins n)) = false"),
            std::string::npos);
}

TEST_F(LeanExporterTests, TraceIsReplayedOnTheModel) {
  auto problem = delayPair();
  problem.transitions1 = {{4, var(6)}, {5, BoolExpr::Not(var(4))}};
  const auto model = buildSafetyModel(problem);
  ModelTrace trace;
  // The value of step 1 is not known and gets one.
  ASSERT_TRUE(findModelTrace(model, {{{6, true}}, {}}, Config::SolverType::CADICAL, trace));
  EXPECT_EQ(trace.output, 0u);
  std::vector<bool> state = trace.start;
  EXPECT_EQ(state, std::vector<bool>(4, false));
  for (size_t step = 0; step < trace.inputs.size(); ++step) {
    const auto nodes = evaluateNodes(model, state, trace.inputs[step]);
    EXPECT_EQ(nodes[model.mismatch[0]], step + 1 == trace.inputs.size());
    for (size_t i = 0; i < state.size(); ++i) {
      state[i] = nodes[model.next[i]];
    }
  }
  // The equal pair has no such run.
  EXPECT_FALSE(findModelTrace(buildSafetyModel(delayPair()), {{{6, true}}, {}, {}},
                              Config::SolverType::CADICAL, trace));
}

}  // namespace
}  // namespace KEPLER_FORMAL::SEC
