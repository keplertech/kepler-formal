// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <string>
#include <unordered_map>

#include "BoolExprCache.h"
#include "model/ClockLevels.h"
#include "proof/StartState.h"
#include "strategy/SequentialEquivalenceStrategy.h"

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

  // The input as each design reads it, and its position in the request.
  std::array<BoolExpr*, 2> input(const std::string& name) {
    const SignalKey signal = key(name);
    std::array<BoolExpr*, 2> result{};
    for (size_t design = 0; design < 2; ++design) {
      models_[design].environmentInputs.push_back(signal);
      result[design] = variable(design, signal);
    }
    request_.inputs.push_back({signal, signal});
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
    request_.outputs.push_back({signal, signal});
  }

  StartState find() {
    request_.models = {&models_[0], &models_[1]};
    return findStartState(request_);
  }

  // Asks the model checker about the outputs that can be unknown.
  void askTheModelChecker() {
    request_.staysKnown = [&](const StartState& reached, size_t output) {
      for (size_t design = 0; design < 2; ++design) {
        SequentialDesignModel model = models_[design];
        for (const auto& [name, id] : ids_) {
          model.displayNameByKey.try_emplace(key(name), name);
        }
        startAtAnyLevel(model, reached.openLevels[design]);
        auto start = reached.reached[design];
        start.emplace(SequentialDesignModel::begunStateKey(), false);
        const auto check = unknownOutputCheck(model, start, request_.outputs[output][design]);
        SequentialEquivalenceStrategy strategy(nullptr, nullptr,
                                               KEPLER_FORMAL::Config::SolverType::KISSAT,
                                               SecEngine::Pdr, SecEncoding::Binary);
        if (strategy.compareFromInitialStates(check.candidate, check.reference, 16).status !=
            SequentialEquivalenceStatus::Equivalent) {
          return false;
        }
      }
      return true;
    };
  }

  std::array<SequentialDesignModel, 2> models_;
  StartStateRequest request_;
  size_t nextVar_ = 2;
  std::unordered_map<std::string, size_t> ids_;
};

BoolExpr* mux(BoolExpr* select, BoolExpr* ifTrue, BoolExpr* ifFalse) {
  return BoolExpr::Or(BoolExpr::And(select, ifTrue),
                      BoolExpr::And(BoolExpr::Not(select), ifFalse));
}

// Issue 377: `r <= r ^ d` in one design and `r <= r ^ ~d` in the other. The
// designs differ, and no input ever gives `r` a known value.
TEST_F(StartStateTests, LeavesOutARegisterThatOnlyDependsOnItself) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      return BoolExpr::Xor(old, design == 0 ? data[0] : BoolExpr::Not(data[1]));
    });
  }
  addOutput("y", r[0], r[1]);
  const auto start = find();
  EXPECT_THAT(start.compared, IsEmpty());
  EXPECT_THAT(start.notCompared, ElementsAre(0u));
  EXPECT_THAT(start.unknownState[1], ElementsAre(key("r")));
}

// A register starts at its declared start value, each design from its own, and
// the comparison starts at time 0.
TEST_F(StartStateTests, ADeclaredStartValueIsWhereARegisterStarts) {
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [](BoolExpr* old) { return BoolExpr::Not(old); });
    models_[design].initialStateValueByKey.emplace(key("r"), design == 1);
  }
  addOutput("y", r[0], r[1]);
  const auto start = find();
  EXPECT_THAT(start.compared, ElementsAre(0u));
  EXPECT_THAT(start.resetTrace, IsEmpty());
  EXPECT_FALSE(start.state[0].at(key("r")));
  EXPECT_TRUE(start.state[1].at(key("r")));
}

// A start value in one design says nothing about the register of the other.
TEST_F(StartStateTests, AStartValueOfOneDesignIsNotTakenForTheOther) {
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [](BoolExpr* old) { return BoolExpr::Not(old); });
  }
  models_[0].initialStateValueByKey.emplace(key("r"), false);
  addOutput("y", r[0], r[1]);
  const auto start = find();
  EXPECT_THAT(start.notCompared, ElementsAre(0u));
  EXPECT_THAT(start.unknownState[0], IsEmpty());
  EXPECT_THAT(start.unknownState[1], ElementsAre(key("r")));
}

// One output each: a register that an input loads, one with a start value, one
// that reads the first, and the input itself. A register that gets its value
// later on is unknown at the start: what the designs do until then is not
// known, so nothing is claimed about the outputs behind it.
TEST_F(StartStateTests, TellsTheOutputsApart) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> loaded{};
  std::array<BoolExpr*, 2> declared{};
  std::array<BoolExpr*, 2> behind{};
  for (size_t design = 0; design < 2; ++design) {
    loaded[design] = addRegister(design, "loaded", [&](BoolExpr*) { return data[design]; });
    declared[design] = addRegister(design, "declared", [&](BoolExpr*) { return data[design]; });
    behind[design] = addRegister(design, "behind", [&](BoolExpr*) { return loaded[design]; });
    models_[design].initialStateValueByKey.emplace(key("declared"), true);
    models_[design].initialStateValueByKey.emplace(key("behind"), true);
  }
  addOutput("a", loaded[0], loaded[1]);
  addOutput("b", declared[0], declared[1]);
  addOutput("c", behind[0], behind[1]);
  addOutput("e", data[0], data[1]);
  const auto start = find();
  EXPECT_THAT(start.compared, ElementsAre(1u, 3u));
  EXPECT_THAT(start.notCompared, ElementsAre(0u, 2u));
  EXPECT_EQ(start.state[0].size(), 1u);
}

// The state is known in one design and not in the other.
TEST_F(StartStateTests, NeedsBothDesigns) {
  const auto reset = input("rst");
  addOutput("y",
            addRegister(0, "r", [&](BoolExpr* old) {
              return BoolExpr::And(BoolExpr::Not(reset[0]), old);
            }),
            addRegister(1, "r", [](BoolExpr* old) { return old; }));
  request_.resetInputs = {{0, true}};
  request_.resetCycles = 1;
  EXPECT_THAT(find().notCompared, ElementsAre(0u));
}

// The state is the one that the declared reset ends in.
TEST_F(StartStateTests, TheDeclaredResetGivesTheState) {
  const auto reset = input("rst_n");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      return BoolExpr::Or(BoolExpr::Not(reset[design]), BoolExpr::Not(old));
    });
  }
  addOutput("y", r[0], r[1]);
  request_.resetInputs = {{0, false}};
  request_.resetCycles = 2;
  const auto start = find();
  EXPECT_THAT(start.compared, ElementsAre(0u));
  EXPECT_TRUE(start.state[0].at(key("r")));
  EXPECT_TRUE(start.state[1].at(key("r")));
  // The step before the first edge of the reset and two for each cycle.
  ASSERT_EQ(start.resetTrace.size(), 5u);
  for (const auto& step : start.resetTrace) {
    EXPECT_FALSE(step[0]);
  }
}

// `armed` can only be set, by `arm`, and the reset does not clear it. The other
// inputs are unknown during the reset, so `armed` stays unknown, with or
// without a start value: no input can bring back the value it had before.
TEST_F(StartStateTests, EveryOtherInputIsUnknownDuringTheReset) {
  const auto reset = input("rst");
  const auto arm = input("arm");
  for (const bool declared : {false, true}) {
    for (size_t design = 0; design < 2; ++design) {
      models_[design] = {};
      for (size_t i = 0; i < 2; ++i) {
        const SignalKey signal = request_.inputs[i][design];
        models_[design].environmentInputs.push_back(signal);
        models_[design].inputVarByKey.emplace(signal, (i == 0 ? reset : arm)[design]->getId());
      }
    }
    request_.outputs = {};
    std::array<BoolExpr*, 2> armed{};
    std::array<BoolExpr*, 2> cleared{};
    for (size_t design = 0; design < 2; ++design) {
      armed[design] = addRegister(design, "armed", [&](BoolExpr* old) {
        return BoolExpr::Or(old, arm[design]);
      });
      cleared[design] = addRegister(design, "cleared", [&](BoolExpr*) {
        return mux(reset[design], BoolExpr::createFalse(), arm[design]);
      });
      if (declared) {
        models_[design].initialStateValueByKey.emplace(key("armed"), false);
      }
    }
    addOutput("y", BoolExpr::And(armed[0], cleared[0]), BoolExpr::And(armed[1], cleared[1]));
    addOutput("z", cleared[0], cleared[1]);
    request_.resetInputs = {{0, true}};
    request_.resetCycles = 3;
    const auto start = find();
    EXPECT_THAT(start.compared, ElementsAre(1u));
    EXPECT_THAT(start.notCompared, ElementsAre(0u));
  }
}

// With a declared reset every register starts unknown, also one with a start
// value.
TEST_F(StartStateTests, ADeclaredResetTakesThePlaceOfStartValues) {
  input("rst");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = addRegister(design, "r", [](BoolExpr* old) { return old; });
    models_[design].initialStateValueByKey.emplace(key("r"), true);
  }
  addOutput("y", r[0], r[1]);
  EXPECT_THAT(find().compared, ElementsAre(0u));
  request_.resetInputs = {{0, true}};
  request_.resetCycles = 1;
  EXPECT_THAT(find().notCompared, ElementsAre(0u));
}

// The one clock runs during the reset, and `clock` is low at its end. The value
// of `en`, which a clock pin reads too, is open there. Without a reset the values
// of both are open at the start.
TEST_F(StartStateTests, TheOneClockRunsDuringTheReset) {
  const auto clock = input("clock");
  const auto enable = input("en");
  const auto reset = input("rst");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    auto& model = models_[design];
    model.displayNameByKey = {{key("clock"), "clock"}, {key("en"), "en"}, {key("rst"), "rst"}};
    model.pinsByStateKey[key("r")].clock = clock[design];
    addInputLevels(model, {"clock", "en"});
    const auto level = [&](const std::string& name) {
      return BoolExpr::Var(
          model.inputVarByKey.at(SequentialDesignModel::clockLevelStateKey(key(name))));
    };
    nextVar_ = std::max({nextVar_, level("clock")->getId() + 1, level("en")->getId() + 1});
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      BoolExpr* rises = BoolExpr::And(BoolExpr::Not(level("clock")), clock[design]);
      return mux(rises, mux(reset[design], BoolExpr::createFalse(), enable[design]), old);
    });
  }
  addOutput("y", r[0], r[1]);
  auto start = find();
  EXPECT_THAT(start.notCompared, ElementsAre(0u));
  EXPECT_THAT(start.openLevels[0], ElementsAre(key("clock"), key("en")));
  EXPECT_THAT(start.unknownState[0], ElementsAre(key("r")));

  request_.resetInputs = {{2, true}};
  request_.resetCycles = 1;
  start = find();
  EXPECT_THAT(start.compared, ElementsAre(0u));
  EXPECT_FALSE(start.state[0].at(key("r")));
  EXPECT_THAT(start.openLevels[0], ElementsAre(key("en")));
  EXPECT_THAT(start.resetTrace,
              ElementsAre(ElementsAre(false, false, true), ElementsAre(true, false, true),
                          ElementsAre(false, false, true)));
}

// `r` is cleared by the clock of the pin `clock | test`. During the reset `test`
// is unknown like every input, so the clock may never fall and `r` may keep what
// it held. It is known only if the reset declares that `test` is 0.
TEST_F(StartStateTests, AnInputThatGatesAClockIsUnknownDuringTheReset) {
  const auto clock = input("clock");
  const auto test = input("test");
  const auto reset = input("rst");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    auto& model = models_[design];
    model.displayNameByKey = {{key("clock"), "clock"}, {key("test"), "test"}, {key("rst"), "rst"}};
    // `other` makes `clock` the clock of a register in every case.
    model.pinsByStateKey[key("other")].clock = BoolExpr::Not(clock[design]);
    model.pinsByStateKey[key("r")].clock = BoolExpr::Or(clock[design], test[design]);
    addInputLevels(model, {"clock", "test"});
    const auto level = [&](const std::string& name) {
      return BoolExpr::Var(
          model.inputVarByKey.at(SequentialDesignModel::clockLevelStateKey(key(name))));
    };
    nextVar_ = std::max({nextVar_, level("clock")->getId() + 1, level("test")->getId() + 1});
    r[design] = addRegister(design, "r", [&](BoolExpr* old) {
      BoolExpr* rises = BoolExpr::And(BoolExpr::Not(BoolExpr::Or(level("clock"), level("test"))),
                                      BoolExpr::Or(clock[design], test[design]));
      return mux(BoolExpr::And(rises, reset[design]), BoolExpr::createFalse(), old);
    });
  }
  addOutput("y", r[0], r[1]);
  request_.resetCycles = 2;
  request_.resetInputs = {{2, true}};
  EXPECT_THAT(find().notCompared, ElementsAre(0u));
  EXPECT_THAT(find().runningClocks, ElementsAre(0u));
  request_.resetInputs = {{2, true}, {1, true}};
  EXPECT_THAT(find().notCompared, ElementsAre(0u));
  request_.resetInputs = {{2, true}, {1, false}};
  EXPECT_THAT(find().compared, ElementsAre(0u));
  // The declared value makes `clock` the clock of `r`, also without `other`.
  for (auto& model : models_) {
    model.pinsByStateKey.erase(key("other"));
  }
  EXPECT_THAT(find().compared, ElementsAre(0u));
  request_.resetInputs = {{2, true}};
  EXPECT_THAT(find().clocks, IsEmpty());
  EXPECT_THAT(find().notCompared, ElementsAre(0u));
}

// Of several clocks only those run in the reset that it names. The output of a
// block that is set as a boundary can be one, and an inverted input as well.
TEST_F(StartStateTests, OnlyTheNamedOnesOfSeveralClocksRun) {
  const auto plain = input("block_clk");
  const auto inverted = input("other_clk");
  const auto gate = input("en");
  input("rst");
  for (size_t design = 0; design < 2; ++design) {
    auto& model = models_[design];
    model.displayNameByKey = {{key("block_clk"), "block_clk"},
                              {key("other_clk"), "other_clk"},
                              {key("en"), "en"},
                              {key("rst"), "rst"}};
    addInputLevels(model, {"block_clk", "other_clk", "en"});
    model.pinsByStateKey[key("a")].clock = plain[design];
    model.pinsByStateKey[key("b")].clock = BoolExpr::Not(inverted[design]);
    model.pinsByStateKey[key("c")].clock = BoolExpr::And(plain[design], gate[design]);
  }
  request_.resetInputs = {{3, true}};
  request_.resetCycles = 1;
  using Step = std::vector<bool>;
  const Step rests{false, false, false, true};
  auto start = find();
  EXPECT_THAT(start.clocks, ElementsAre(0u, 1u));
  EXPECT_THAT(start.runningClocks, IsEmpty());
  EXPECT_THAT(start.resetTrace, ElementsAre(rests, rests, rests));
  request_.resetClocks = {1};
  start = find();
  EXPECT_THAT(start.runningClocks, ElementsAre(1u));
  EXPECT_THAT(start.resetTrace, ElementsAre(rests, Step{false, true, false, true}, rests));
  for (size_t design = 0; design < 2; ++design) {
    EXPECT_THAT(start.openLevels[design], ElementsAre(key("block_clk"), key("en")));
  }
  request_.resetClocks = {0, 1};
  EXPECT_THAT(find().resetTrace, ElementsAre(rests, Step{true, true, false, true}, rests));
}

// A named input is no clock when a register reads it and no clock pin does. The
// clock of one design, the gate of a clock and an input that nothing reads pass.
TEST_F(StartStateTests, ANamedInputThatIsOnlyDataIsNoClock) {
  const auto clock = input("clock");
  const auto gate = input("en");
  const auto data = input("d");
  input("unread");
  for (size_t design = 0; design < 2; ++design) {
    addRegister(design, "r", [&](BoolExpr* old) {
      return mux(BoolExpr::And(clock[design], gate[design]), data[design], old);
    });
  }
  models_[1].pinsByStateKey[key("r")].clock = BoolExpr::And(clock[1], gate[1]);
  request_.models = {&models_[0], &models_[1]};
  request_.resetClocks = {0, 1, 2, 3};
  EXPECT_THAT(namedNoClocks(request_), ElementsAre(2u));
  request_.resetClocks = {0, 1, 3};
  EXPECT_THAT(namedNoClocks(request_), IsEmpty());
}

// `latch` is open while `clock` is low and follows `en`, which the reset leaves
// unknown. It is open at the end of the reset, so it shows `en` and nothing
// that it held before. `closed` is open while `clock` is high and holds an
// unknown value there.
TEST_F(StartStateTests, AnOpenLatchShowsItsData) {
  const auto clock = input("clock");
  const auto enable = input("en");
  input("rst");
  std::array<std::array<BoolExpr*, 2>, 2> shown{};
  for (size_t design = 0; design < 2; ++design) {
    auto& model = models_[design];
    model.displayNameByKey = {{key("clock"), "clock"}, {key("en"), "en"}, {key("rst"), "rst"}};
    addInputLevels(model, {"clock", "en"});
    const auto level = [&](const std::string& name) {
      return BoolExpr::Var(
          model.inputVarByKey.at(SequentialDesignModel::clockLevelStateKey(key(name))));
    };
    nextVar_ = std::max({nextVar_, level("clock")->getId() + 1, level("en")->getId() + 1});
    for (const bool openWhileHigh : {false, true}) {
      const std::string name = openWhileHigh ? "closed" : "latch";
      BoolExpr* open = openWhileHigh ? level("clock") : BoolExpr::Not(level("clock"));
      addRegister(design, name, [&](BoolExpr* held) {
        return shown[openWhileHigh][design] = mux(open, level("en"), held);
      });
      model.shownStateExprByStateKey.emplace(key(name), shown[openWhileHigh][design]);
    }
  }
  addOutput("y", shown[0][0], shown[0][1]);
  addOutput("z", shown[1][0], shown[1][1]);
  EXPECT_THAT(find().notCompared, ElementsAre(0u, 1u));
  request_.resetInputs = {{2, true}};
  request_.resetCycles = 2;
  // No register has `clock` as its clock, so the reset has to name it.
  EXPECT_THAT(find().notCompared, ElementsAre(0u, 1u));
  request_.resetClocks = {0};
  askTheModelChecker();
  const auto start = find();
  EXPECT_THAT(start.compared, ElementsAre(0u));
  EXPECT_THAT(start.notCompared, ElementsAre(1u));
  EXPECT_THAT(start.unknownState[0], ElementsAre(key("closed")));
}

// `data` has no reset and is loaded before `valid` shows it on `y`, so no input
// makes `y` unknown. `z` shows it from the start.
TEST_F(StartStateTests, AnOutputThatNeverShowsTheUnknownValueIsCompared) {
  const auto reset = input("rst");
  const auto load = input("load");
  const auto data = input("d");
  std::array<BoolExpr*, 2> valid{};
  std::array<BoolExpr*, 2> held{};
  for (size_t design = 0; design < 2; ++design) {
    valid[design] = addRegister(design, "valid", [&](BoolExpr* old) {
      return BoolExpr::And(BoolExpr::Not(reset[design]), BoolExpr::Or(old, load[design]));
    });
    held[design] = addRegister(design, "data", [&](BoolExpr* old) {
      return mux(load[design], data[design], old);
    });
  }
  addOutput("y", BoolExpr::And(valid[0], held[0]), BoolExpr::And(valid[1], held[1]));
  addOutput("z", held[0], held[1]);
  request_.resetInputs = {{0, true}};
  request_.resetCycles = 2;
  EXPECT_THAT(find().notCompared, ElementsAre(0u, 1u));
  askTheModelChecker();
  const auto start = find();
  EXPECT_THAT(start.compared, ElementsAre(0u));
  EXPECT_THAT(start.notCompared, ElementsAre(1u));
  EXPECT_FALSE(start.reached[0].at(key("data")).has_value());
}

// Both outputs of one register without a known value start as opposites. A
// register cannot hold equal values in them: every proof from there is empty.
TEST_F(StartStateTests, BothOutputsOfARegisterStartAsOpposites) {
  const auto data = input("d");
  std::array<BoolExpr*, 2> shown{};
  for (size_t design = 0; design < 2; ++design) {
    BoolExpr* q = addRegister(design, "q", [&](BoolExpr*) { return data[design]; });
    BoolExpr* qn = addRegister(design, "qn", [&](BoolExpr*) { return BoolExpr::Not(data[design]); });
    models_[design].complementedStateRelations.push_back({key("q"), key("qn")});
    shown[design] = BoolExpr::Or(q, qn);
  }
  addOutput("y", shown[0], shown[1]);
  request_.staysKnown = [](const StartState&, size_t) { return true; };
  const auto start = find();
  for (size_t design = 0; design < 2; ++design) {
    EXPECT_NE(start.state[design].at(key("q")), start.state[design].at(key("qn")));
  }
}

}  // namespace
}  // namespace KEPLER_FORMAL::SEC
