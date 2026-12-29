// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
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

  // Checks what a certificate says by trying every state and input, without a
  // solver and without the search that made it.
  static void expectValid(const SafetyModel& model, const InvariantCertificate& certificate) {
    const auto states = allValues(model.states.size());
    const auto inputs = allValues(model.inputs.size());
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
    ASSERT_FALSE(certificate.window.empty());
    ASSERT_LE(certificate.window.size(), model.resetCycles + 1);
    for (const auto& state : states) {
      const auto atStart = evaluateNodes(model, state, std::vector<bool>(model.inputs.size()));
      const bool starts =
          std::all_of(model.startValues.begin(), model.startValues.end(),
                      [&state](const auto& value) { return state[value.first] == value.second; }) &&
          std::all_of(model.startConditions.begin(), model.startConditions.end(),
                      [&atStart](size_t node) { return atStart[node]; });
      if (starts) {
        EXPECT_TRUE(holds(certificate.window.front(), state));
      }
      for (const auto& input : inputs) {
        const auto nodes = evaluateNodes(model, state, input);
        const auto after = next(nodes);
        if (resets(input, true)) {
          for (size_t k = 0; k < model.resetCycles; ++k) {
            const size_t from = std::min(k, certificate.window.size() - 1);
            const size_t to = std::min(k + 1, certificate.window.size() - 1);
            if (holds(certificate.window[from], state)) {
              EXPECT_TRUE(holds(certificate.window[to], after));
            }
          }
        }
        if (!resets(input, false)) {
          continue;
        }
        if (holds(certificate.window.back(), state) &&
            !(model.assumesFirstStep && wrong(nodes, true))) {
          EXPECT_TRUE(holds(certificate.invariant, state));
          EXPECT_FALSE(wrong(nodes, false));
        }
        if (holds(certificate.invariant, state)) {
          if (certificate.assumesOutputs) {
            if (wrong(nodes, false)) {
              continue;
            }
            for (const auto& following : inputs) {
              if (resets(following, false)) {
                EXPECT_FALSE(wrong(evaluateNodes(model, after, following), false));
              }
            }
          } else {
            EXPECT_FALSE(wrong(nodes, false));
          }
          EXPECT_TRUE(holds(certificate.invariant, after));
        }
      }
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

TEST_F(LeanExporterTests, RightOutputsCanBeTheirOwnInvariant) {
  const auto certificate = certify(buildSafetyModel(delayPair()), {});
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
