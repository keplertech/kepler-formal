// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <functional>
#include <string>
#include <unordered_map>

#include "BoolExprCache.h"
#include "proof/StartState.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using ::testing::ElementsAre;
using ::testing::IsEmpty;

// Two designs of registers and outputs over shared inputs. The tests give the
// next value of every register.
class StartStateTests : public ::testing::Test {
 protected:
  void TearDown() override { BoolExprCache::destroy(); }

  SignalKey key(const std::string& name) {
    const auto id = ids_.try_emplace(name, ids_.size() + 1).first->second;
    SignalKey result;
    result.first.push_back(id);
    result.second.push_back(id);
    return result;
  }

  BoolExpr* variable(size_t design, const SignalKey& signal) {
    const size_t var = nextVar_++;
    models_[design].inputVarByKey.emplace(signal, var);
    return BoolExpr::Var(var);
  }

  // The input as each design reads it, and its position in the search.
  std::array<BoolExpr*, 2> input(const std::string& name) {
    const SignalKey signal = key(name);
    std::array<BoolExpr*, 2> result{};
    for (size_t design = 0; design < 2; ++design) {
      models_[design].environmentInputs.push_back(signal);
      result[design] = variable(design, signal);
    }
    search_.inputs.push_back({signal, signal});
    return result;
  }

  BoolExpr* addRegister(size_t design, const std::string& name,
                        const std::function<BoolExpr*(BoolExpr*)>& next) {
    const SignalKey signal = key(name);
    models_[design].stateBits.push_back(signal);
    BoolExpr* value = variable(design, signal);
    models_[design].nextStateExprByStateKey.emplace(signal, next(value));
    return value;
  }

  void addOutput(const std::string& name, BoolExpr* output0, BoolExpr* output1) {
    const SignalKey signal = key(name);
    models_[0].observedOutputExprByKey.emplace(signal, output0);
    models_[1].observedOutputExprByKey.emplace(signal, output1);
    search_.outputs.push_back({signal, signal});
  }

  StartStates find() {
    search_.models = {&models_[0], &models_[1]};
    return findStartStates(search_);
  }

  std::array<SequentialDesignModel, 2> models_;
  StartStateSearch search_;
  size_t nextVar_ = 2;
  std::unordered_map<std::string, size_t> ids_;
};

BoolExpr* mux(BoolExpr* select, BoolExpr* ifTrue, BoolExpr* ifFalse) {
  return BoolExpr::Or(BoolExpr::And(select, ifTrue),
                      BoolExpr::And(BoolExpr::Not(select), ifFalse));
}

// Issue 377: `r <= r ^ d` in one design and `r <= r ^ ~d` in the other. The
// designs differ, and no input ever gives `r` a known value.
TEST_F(StartStateTests, FindsNoneForARegisterThatOnlyDependsOnItself) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      return BoolExpr::Xor(old, design == 0 ? data[0] : BoolExpr::Not(data[1]));
    });
  }
  addOutput("y", r[0], r[1]);
  const auto result = find();
  EXPECT_THAT(result.found, IsEmpty());
  EXPECT_THAT(result.notFound, ElementsAre(0u));
}

// `y = en ? d : r` is known in every step with `en` set, and `r` never is: one
// known value of an output says nothing about the steps it is unknown in.
TEST_F(StartStateTests, FindsNoneForAnOutputThatIsKnownInSomeStepsOnly) {
  const auto data = input("d");
  const auto enable = input("en");
  std::array<BoolExpr*, 2> y{};
  for (size_t design = 0; design < 2; ++design) {
    y[design] = mux(enable[design], data[design],
                    addRegister(design, "r", [&](BoolExpr* old) {
                      return BoolExpr::Xor(old, data[design]);
                    }));
  }
  addOutput("y", y[0], y[1]);
  EXPECT_THAT(find().notFound, ElementsAre(0u));
}

// A register starts at its declared start value: with these values alone an
// output is compared from the start, each design from its own.
TEST_F(StartStateTests, ADeclaredStartValueStartsARegisterUp) {
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [](BoolExpr* old) { return BoolExpr::Not(old); });
    models_[design].initialStateValueByKey.emplace(key("r"), design == 1);
  }
  addOutput("y", r[0], r[1]);
  const auto result = find();
  EXPECT_THAT(result.notFound, IsEmpty());
  ASSERT_EQ(result.found.size(), 1u);
  EXPECT_THAT(result.found[0].inputs, IsEmpty());
  EXPECT_FALSE(result.found[0].state[0].at(key("r")));
  EXPECT_TRUE(result.found[0].state[1].at(key("r")));
  EXPECT_THAT(result.unknownAfterReset, ElementsAre(false));
}

// A start value in one design says nothing about the register of the other.
TEST_F(StartStateTests, AStartValueOfOneDesignIsNotTakenForTheOther) {
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [](BoolExpr* old) { return BoolExpr::Not(old); });
  }
  models_[0].initialStateValueByKey.emplace(key("r"), false);
  addOutput("y", r[0], r[1]);
  EXPECT_THAT(find().notFound, ElementsAre(0u));
}

// `a` has a start value and `b` needs an input: `a` is compared from the start
// all the same, not only from where the sequence for `b` ends.
TEST_F(StartStateTests, AStartValueCountsFromTheStartNextToOtherOutputs) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> declared{};
  std::array<BoolExpr*, 2> loaded{};
  for (size_t design = 0; design < 2; ++design) {
    declared[design] = addRegister(design, "declared", [&](BoolExpr*) { return data[design]; });
    loaded[design] = addRegister(design, "loaded", [&](BoolExpr*) { return data[design]; });
    models_[design].initialStateValueByKey.emplace(key("declared"), false);
  }
  addOutput("a", declared[0], declared[1]);
  addOutput("b", loaded[0], loaded[1]);
  const auto result = find();
  ASSERT_EQ(result.found.size(), 2u);
  EXPECT_THAT(result.found[0].outputs, ElementsAre(0u));
  EXPECT_THAT(result.found[0].inputs, IsEmpty());
  EXPECT_THAT(result.found[1].outputs, ElementsAre(1u));
  EXPECT_EQ(result.found[1].inputs.size(), 1u);
}

// One output each: a register that is loaded, one that keeps its value, and
// the input itself. The answer is per output.
TEST_F(StartStateTests, TellsTheOutputsApart) {
  const auto data = input("d");
  const auto enable = input("en");
  std::array<BoolExpr*, 2> loaded{};
  std::array<BoolExpr*, 2> held{};
  for (size_t design = 0; design < 2; ++design) {
    loaded[design] = addRegister(design, "loaded", [&](BoolExpr* old) {
      return mux(enable[design], data[design], old);
    });
    held[design] = addRegister(design, "held", [](BoolExpr* old) { return old; });
  }
  addOutput("a", loaded[0], loaded[1]);
  addOutput("b", held[0], held[1]);
  addOutput("c", data[0], data[1]);
  const auto result = find();
  EXPECT_THAT(result.notFound, ElementsAre(1u));
  ASSERT_EQ(result.found.size(), 1u);
  EXPECT_THAT(result.found[0].outputs, ElementsAre(0u, 2u));
  EXPECT_THAT(result.unknownAfterReset, ElementsAre(true, true, false));
}

// One design can be started up and the other cannot.
TEST_F(StartStateTests, NeedsBothDesigns) {
  const auto data = input("d");
  addOutput("y", addRegister(0, "r", [&](BoolExpr*) { return data[0]; }),
            addRegister(1, "r", [](BoolExpr* old) { return old; }));
  EXPECT_THAT(find().notFound, ElementsAre(0u));
}

// The values of the state are those that the sequence gives when it is run
// again, each register from either value.
TEST_F(StartStateTests, TheStateIsWhereTheSequenceEnds) {
  const auto data = input("d");
  const auto enable = input("en");
  std::array<std::array<BoolExpr*, 3>, 2> chain{};
  for (size_t design = 0; design < 2; ++design) {
    BoolExpr* value = data[design];
    for (size_t i = 0; i < 3; ++i) {
      value = chain[design][i] =
          addRegister(design, "r" + std::to_string(i),
                      [&](BoolExpr* old) { return mux(enable[design], value, old); });
    }
  }
  addOutput("y", chain[0][2], chain[1][2]);
  const auto result = find();
  ASSERT_EQ(result.found.size(), 1u);
  const auto& found = result.found[0];
  EXPECT_GE(found.inputs.size(), 3u);
  for (size_t design = 0; design < 2; ++design) {
    const auto& model = models_[design];
    ASSERT_EQ(found.state[design].size(), 3u);
    for (const bool start : {false, true}) {
      std::unordered_map<SignalKey, bool, SignalKeyHash> state;
      for (const auto& bit : model.stateBits) {
        state.emplace(bit, start);
      }
      for (const auto& step : found.inputs) {
        std::unordered_map<size_t, bool> values;
        for (size_t i = 0; i < step.size(); ++i) {
          values.emplace(model.inputVarByKey.at(search_.inputs[i][design]), step[i]);
        }
        for (const auto& [bit, value] : state) {
          values.emplace(model.inputVarByKey.at(bit), value);
        }
        for (auto& [bit, value] : state) {
          value = model.nextStateExprByStateKey.at(bit)->evaluate(values);
        }
      }
      EXPECT_EQ(state, found.state[design]) << "design " << design << " from " << start;
    }
  }
}

// The declared reset comes first in the sequence and is then released.
TEST_F(StartStateTests, TheDeclaredResetComesFirst) {
  const auto reset = input("rst_n");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      return BoolExpr::And(reset[design], BoolExpr::Not(old));
    });
  }
  addOutput("y", r[0], r[1]);
  search_.resetInputs = {{0, false}};
  search_.resetCycles = 2;
  const auto result = find();
  ASSERT_EQ(result.found.size(), 1u);
  // The step before the first edge of the reset and two for each cycle.
  ASSERT_EQ(result.found[0].inputs.size(), 5u);
  for (const auto& step : result.found[0].inputs) {
    EXPECT_FALSE(step[0]);
  }
  EXPECT_THAT(result.unknownAfterReset, ElementsAre(false));
}

// The search ends at its limit of steps: a chain of five registers takes five.
TEST_F(StartStateTests, SearchesAsLongAsTheLimitSays) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> last{};
  for (size_t design = 0; design < 2; ++design) {
    BoolExpr* value = data[design];
    for (size_t i = 0; i < 5; ++i) {
      BoolExpr* before = value;
      value = addRegister(design, "r" + std::to_string(i),
                          [&](BoolExpr*) { return before; });
    }
    last[design] = value;
  }
  addOutput("y", last[0], last[1]);
  search_.steps = 4;
  EXPECT_THAT(find().notFound, ElementsAre(0u));
  search_.steps = 8;
  EXPECT_EQ(find().found.size(), 1u);
}

}  // namespace
}  // namespace KEPLER_FORMAL::SEC
