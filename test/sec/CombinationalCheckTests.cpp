// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <array>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>

#include "BoolExprCache.h"
#include "proof/CombinationalCheck.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using ::testing::ElementsAre;

// Two designs of registers and outputs over shared inputs. A register and its net
// are named in both designs as the test says.
class CombinationalCheckTests : public ::testing::Test {
 protected:
  void TearDown() override { BoolExprCache::destroy(); }

  SignalKey newKey() {
    ++lastId_;
    SignalKey key;
    key.first.push_back(lastId_);
    key.second.push_back(lastId_);
    return key;
  }

  std::array<BoolExpr*, 2> input(const std::string& name) {
    const SignalKey signal = newKey();
    std::array<BoolExpr*, 2> result{};
    for (size_t design = 0; design < 2; ++design) {
      models_[design].environmentInputs.push_back(signal);
      models_[design].displayNameByKey.emplace(signal, name);
      result[design] = variable(design, signal);
    }
    request_.inputs.push_back({signal, signal});
    return result;
  }

  // A register without a next value yet.
  BoolExpr* state(size_t design, const std::string& name) {
    return state(design, name, newKey());
  }

  BoolExpr* state(size_t design, const std::string& name, const SignalKey& key) {
    models_[design].stateBits.push_back(key);
    models_[design].displayNameByKey.emplace(key, name);
    BoolExpr* value = variable(design, key);
    keyOf_[design].emplace(value, key);
    return value;
  }

  void next(size_t design, BoolExpr* state, BoolExpr* value) {
    models_[design].nextStateExprByStateKey.emplace(keyOf_[design].at(state), value);
  }

  void startsAt(size_t design, BoolExpr* state, bool value) {
    models_[design].initialStateValueByKey.emplace(keyOf_[design].at(state), value);
  }

  // The inverted output of the flip-flop with the output `state`.
  BoolExpr* invertedOutput(size_t design, BoolExpr* output, const std::string& name) {
    BoolExpr* inverse = state(design, name);
    models_[design].complementedStateRelations.push_back(
        {keyOf_[design].at(output), keyOf_[design].at(inverse)});
    return inverse;
  }

  // A net without a driver.
  BoolExpr* undriven(size_t design, uint64_t number) { return unknown(design, number, 0); }

  // An unknown value: 1 for what a memory gives outside its rows, 2 and 3 for an x
  // in the word that a reset loads.
  BoolExpr* unknown(size_t design, uint64_t number, naja::NL::NLID::DesignObjectID place) {
    const SignalKey key{{uint64_t{1} << 61, number}, {place}};
    BoolExpr* value = state(design, "undriven#" + std::to_string(number), key);
    next(design, value, value);
    return value;
  }

  void output(BoolExpr* output0, BoolExpr* output1) {
    const SignalKey signal = newKey();
    models_[0].observedOutputExprByKey.emplace(signal, output0);
    models_[1].observedOutputExprByKey.emplace(signal, output1);
    request_.outputs.push_back({signal, signal});
  }

  CombinationalCheck check() {
    request_.models = {&models_[0], &models_[1]};
    return checkCombinationally(request_, KEPLER_FORMAL::Config::SolverType::KISSAT);
  }

  std::array<SequentialDesignModel, 2> models_;

 private:
  // The variables of the two designs differ, as after an extraction.
  BoolExpr* variable(size_t design, const SignalKey& signal) {
    const size_t var = nextVar_[design]++;
    models_[design].inputVarByKey.emplace(signal, var);
    return BoolExpr::Var(var);
  }

  StartStateRequest request_;
  std::array<size_t, 2> nextVar_{2, 5};
  std::array<std::unordered_map<BoolExpr*, SignalKey>, 2> keyOf_;
  uint64_t lastId_ = 0;
};

// Registers that nothing resets: every value they take is the same function of
// what they held.
TEST_F(CombinationalCheckTests, ProvesAnOutputWithoutAStart) {
  const auto d = input("d");
  std::array<BoolExpr*, 2> r{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = state(design, "r");
    next(design, r[design], BoolExpr::Xor(r[design], d[design]));
  }
  // The same function in another form.
  output(BoolExpr::And(r[0], d[0]),
         BoolExpr::Not(BoolExpr::Or(BoolExpr::Not(r[1]), BoolExpr::Not(d[1]))));
  EXPECT_THAT(check().proved, ElementsAre(true));
}

// Issue 377: `r <= r ^ d` in one design and `r <= r ^ ~d` in the other.
TEST_F(CombinationalCheckTests, LeavesOutARegisterWithAnotherNextValue) {
  const auto d = input("d");
  const auto e = input("e");
  std::array<BoolExpr*, 2> r{};
  std::array<BoolExpr*, 2> behind{};
  std::array<BoolExpr*, 2> other{};
  for (size_t design = 0; design < 2; ++design) {
    r[design] = state(design, "r");
    behind[design] = state(design, "behind");
    other[design] = state(design, "other");
    next(design, r[design],
         BoolExpr::Xor(r[design], design == 0 ? d[0] : BoolExpr::Not(d[1])));
    next(design, behind[design], r[design]);
    next(design, other[design], BoolExpr::And(other[design], e[design]));
  }
  output(r[0], r[1]);
  output(behind[0], behind[1]);
  output(other[0], other[1]);
  EXPECT_THAT(check().proved, ElementsAre(false, false, true));
}

// design0 has one register where design1 has two. The two can power up with
// different values, and then the outputs differ from each other, as they never do
// in design0. The name `r` fits one of the two.
TEST_F(CombinationalCheckTests, ACopiedRegisterHasNoPartner) {
  const auto d = input("d");
  BoolExpr* r = state(0, "r");
  next(0, r, d[0]);
  BoolExpr* copy1 = state(1, "r");
  BoolExpr* copy2 = state(1, "r_copy");
  next(1, copy1, d[1]);
  next(1, copy2, d[1]);
  std::array<BoolExpr*, 2> other{};
  for (size_t design = 0; design < 2; ++design) {
    other[design] = state(design, "other");
    next(design, other[design], BoolExpr::Not(d[design]));
  }
  output(r, copy1);
  output(r, copy2);
  output(other[0], other[1]);
  const auto result = check();
  EXPECT_THAT(result.proved, ElementsAre(false, false, true));
  EXPECT_EQ(result.pairs, 1u);
}

// The copies of a counter read each other, and keep their value while `enable` is
// 0.
TEST_F(CombinationalCheckTests, FindsTheCopiesOfRegistersThatReadEachOther) {
  const auto enable = input("enable");
  const auto counter = [&](size_t design, const std::string& name) {
    std::array<BoolExpr*, 2> bits{state(design, name + "[0]"), state(design, name + "[1]")};
    next(design, bits[0], BoolExpr::Xor(bits[0], enable[design]));
    next(design, bits[1],
         BoolExpr::Xor(bits[1], BoolExpr::And(bits[0], enable[design])));
    return bits;
  };
  const auto c0 = counter(0, "c");
  const auto c1 = counter(1, "c");
  const auto copy = counter(1, "c_copy");
  output(c0[1], c1[1]);
  output(c0[1], copy[1]);
  const auto result = check();
  EXPECT_THAT(result.proved, ElementsAre(false, false));
  EXPECT_EQ(result.pairs, 0u);
}

TEST_F(CombinationalCheckTests, EqualCopiesInBothDesignsPairByName) {
  const auto d = input("d");
  std::array<std::array<BoolExpr*, 2>, 2> copies{};
  for (size_t design = 0; design < 2; ++design) {
    for (size_t i = 0; i < 2; ++i) {
      copies[design][i] = state(design, "r" + std::to_string(i));
      next(design, copies[design][i], d[design]);
    }
  }
  output(copies[0][0], copies[1][0]);
  output(copies[0][1], copies[1][1]);
  EXPECT_THAT(check().proved, ElementsAre(true, true));
}

// Without a name in common the next-state functions tell which is which.
TEST_F(CombinationalCheckTests, PairsRenamedRegistersByTheirFunction) {
  const auto d = input("d");
  const auto e = input("e");
  std::array<std::array<BoolExpr*, 2>, 2> registers{};
  for (size_t design = 0; design < 2; ++design) {
    BoolExpr* first = state(design, design == 0 ? "a" : "x");
    BoolExpr* second = state(design, design == 0 ? "b" : "y");
    registers[design] = {first, second};
    // design1 has them in the other order.
    BoolExpr* sum = registers[design][design];
    BoolExpr* product = registers[design][1 - design];
    next(design, sum, BoolExpr::Xor(sum, d[design]));
    next(design, product, BoolExpr::And(BoolExpr::Or(product, d[design]), e[design]));
  }
  output(registers[0][0], registers[1][1]);
  output(registers[0][1], registers[1][0]);
  EXPECT_THAT(check().proved, ElementsAre(true, true));
}

// The register of a clocked memory read has a partner of the same name or none.
TEST_F(CombinationalCheckTests, PairsARegisterThatReadsAMemoryOnlyByItsName) {
  const auto d = input("d");
  const auto reads = [&](const std::string& name) {
    std::array<BoolExpr*, 2> registers{};
    for (size_t design = 0; design < 2; ++design) {
      const SignalKey key = newKey();
      registers[design] = state(design, design == 0 ? "read_" + name : name, key);
      next(design, registers[design], d[design]);
      models_[design].memoryReadRegisters.insert(key);
    }
    return registers;
  };
  const auto other = reads("other");
  output(other[0], other[1]);
  EXPECT_THAT(check().proved, ElementsAre(false));

  const SignalKey key0 = newKey();
  const SignalKey key1 = newKey();
  BoolExpr* same0 = state(0, "same", key0);
  BoolExpr* same1 = state(1, "same", key1);
  next(0, same0, BoolExpr::Not(d[0]));
  next(1, same1, BoolExpr::Not(d[1]));
  models_[0].memoryReadRegisters.insert(key0);
  models_[1].memoryReadRegisters.insert(key1);
  output(same0, same1);
  EXPECT_THAT(check().proved, ElementsAre(false, true));
}

// A flip-flop that stores the complement of its data, with the name of the
// register it implements.
TEST_F(CombinationalCheckTests, ReadsAComplementStoringFlipFlopThroughAnInverter) {
  const auto d = input("d");
  BoolExpr* r0 = state(0, "r$_DFF_P_/Q");
  next(0, r0, BoolExpr::Xor(r0, d[0]));
  const SignalKey key = newKey();
  BoolExpr* r1 = state(1, "r$_DFF_P_/QN", key);
  models_[1].complementStoringStates.insert(key);
  next(1, r1, BoolExpr::Xor(r1, d[1]));
  output(r0, BoolExpr::Not(r1));
  output(r0, r1);
  EXPECT_THAT(check().proved, ElementsAre(true, false));
}

// Both outputs of one flip-flop in design1. Q and QN never are equal, so
// `Q ^ QN` is 1.
TEST_F(CombinationalCheckTests, ReadsTheInvertedOutputOfAFlipFlopAsItsInverse) {
  const auto d = input("d");
  BoolExpr* q0 = state(0, "r");
  next(0, q0, d[0]);
  BoolExpr* q1 = state(1, "r");
  next(1, q1, d[1]);
  BoolExpr* qn1 = invertedOutput(1, q1, "r/QN");
  next(1, qn1, BoolExpr::Not(d[1]));
  output(BoolExpr::Not(q0), qn1);
  output(BoolExpr::createTrue(), BoolExpr::Xor(q1, qn1));
  const auto result = check();
  EXPECT_THAT(result.proved, ElementsAre(true, true));
  EXPECT_THAT(result.registers, ElementsAre(1u, 1u));
}

// Start values that make both outputs of a flip-flop 0, and a next value that
// does. No flip-flop does that, so nothing may be proved with it.
TEST_F(CombinationalCheckTests, TwoEqualOutputsOfAFlipFlopProveNothing) {
  const auto d = input("d");
  for (const bool byStart : {true, false}) {
    const std::string name = byStart ? "a" : "b";
    BoolExpr* q0 = state(0, name);
    next(0, q0, d[0]);
    BoolExpr* q1 = state(1, name);
    next(1, q1, d[1]);
    BoolExpr* qn1 = invertedOutput(1, q1, name + "/QN");
    next(1, qn1, byStart ? BoolExpr::Not(d[1]) : d[1]);
    if (byStart) {
      startsAt(0, q0, false);
      startsAt(1, q1, false);
      startsAt(1, qn1, false);
    }
    output(q0, q1);
  }
  EXPECT_THAT(check().proved, ElementsAre(false, false));
}

TEST_F(CombinationalCheckTests, DeclaredStartValuesHaveToAgree) {
  const auto d = input("d");
  // By output: the start value of design0 and of design1.
  const std::vector<std::array<std::optional<bool>, 2>> starts{
      {false, false}, {false, true}, {false, std::nullopt}, {std::nullopt, true}};
  for (size_t i = 0; i < starts.size(); ++i) {
    std::array<BoolExpr*, 2> r{};
    for (size_t design = 0; design < 2; ++design) {
      r[design] = state(design, "r" + std::to_string(i));
      next(design, r[design], BoolExpr::And(r[design], d[design]));
      if (starts[i][design].has_value()) {
        startsAt(design, r[design], *starts[i][design]);
      }
    }
    output(r[0], r[1]);
  }
  EXPECT_THAT(check().proved, ElementsAre(true, false, false, false));
}

// A register that is never written is no net without a driver, although both keep
// one unknown value for ever. Two nets without a driver are paired.
TEST_F(CombinationalCheckTests, ANetWithoutADriverIsNoRegister) {
  const auto d = input("d");
  BoolExpr* kept = state(0, "kept");
  next(0, kept, kept);
  output(BoolExpr::And(kept, d[0]), BoolExpr::And(undriven(1, 7), d[1]));
  EXPECT_THAT(check().proved, ElementsAre(false));
}

TEST_F(CombinationalCheckTests, NetsWithoutADriverPairAmongThemselves) {
  const auto d = input("d");
  output(BoolExpr::And(undriven(0, 4), d[0]), BoolExpr::And(undriven(1, 7), d[1]));
  EXPECT_THAT(check().proved, ElementsAre(true));
}

// What a memory gives outside its rows is another value in each design. It is no
// part of a formula that does not depend on it, and only there.
TEST_F(CombinationalCheckTests, DataOutsideTheRowsOfAMemoryIsReadOnlyWhereItMatters) {
  const auto isOutside = input("r_is_past_the_last_row");
  const auto d = input("d");
  std::array<std::array<BoolExpr*, 7>, 2> y{};
  for (size_t design = 0; design < 2; ++design) {
    BoolExpr* inside = BoolExpr::Not(isOutside[design]);
    BoolExpr* cell = state(design, "m");
    next(design, cell, d[design]);
    std::array<BoolExpr*, 2> reads{};
    for (size_t bit = 0; bit < 2; ++bit) {
      BoolExpr* data = unknown(design, 10 + bit, 1);
      reads[bit] = BoolExpr::Or(BoolExpr::And(isOutside[design], data),
                                BoolExpr::And(inside, cell));
    }
    const auto loads = [&](const std::string& name, BoolExpr* value) {
      BoolExpr* q = state(design, name);
      next(design, q, value);
      return q;
    };
    y[design][0] = BoolExpr::And(inside, reads[0]);
    y[design][1] = reads[0];
    // Two reads behind one condition, and only one of them behind it.
    y[design][2] = BoolExpr::And(inside, BoolExpr::Xor(reads[0], reads[1]));
    y[design][3] = BoolExpr::Xor(BoolExpr::And(inside, reads[0]), reads[1]);
    // A register that takes the data only inside the rows, and one that takes all.
    y[design][4] = loads("guarded", BoolExpr::And(inside, reads[0]));
    y[design][5] = BoolExpr::And(inside, loads("open", reads[0]));
    // An x in the word that a reset loads stays what it is.
    y[design][6] = BoolExpr::And(inside, BoolExpr::Or(BoolExpr::And(isOutside[design],
                                                                    unknown(design, 20, 3)),
                                                      cell));
  }
  for (size_t i = 0; i < y[0].size(); ++i) {
    output(y[0][i], y[1][i]);
  }
  // Masked in one design and 0 for another address in the other one.
  output(y[0][0], BoolExpr::And(y[1][0], d[1]));
  EXPECT_THAT(check().proved,
              ElementsAre(true, false, true, false, true, false, false, false));
}

// The value of a clock before the step is no register: both designs read one
// clock.
TEST_F(CombinationalCheckTests, TheClockIsASharedInput) {
  const auto clock = input("clk");
  const auto d = input("d");
  std::array<std::array<BoolExpr*, 2>, 2> registers{};
  for (size_t design = 0; design < 2; ++design) {
    auto& model = models_[design];
    const SignalKey clockKey = model.environmentInputs.front();
    const SignalKey levelKey = SequentialDesignModel::clockLevelStateKey(clockKey);
    BoolExpr* level = state(design, "clk#level", levelKey);
    next(design, level, clock[design]);
    startsAt(design, level, false);
    model.clockLevelInputs.push_back(clockKey);
    for (const bool sameEdge : {true, false}) {
      const bool rising = sameEdge || design == 0;
      BoolExpr* r = state(design, sameEdge ? "r" : "edge");
      BoolExpr* edge = rising ? BoolExpr::And(clock[design], BoolExpr::Not(level))
                              : BoolExpr::And(BoolExpr::Not(clock[design]), level);
      next(design, r, BoolExpr::Or(BoolExpr::And(edge, d[design]),
                                   BoolExpr::And(BoolExpr::Not(edge), r)));
      registers[design][sameEdge ? 0 : 1] = r;
    }
  }
  output(registers[0][0], registers[1][0]);
  output(registers[0][1], registers[1][1]);
  const auto result = check();
  EXPECT_THAT(result.proved, ElementsAre(true, false));
  EXPECT_THAT(result.registers, ElementsAre(2u, 2u));
}

// What a model leaves out has a variable that nothing stands for.
TEST_F(CombinationalCheckTests, AnOutputThatReadsWhatIsLeftOutIsNotProved) {
  const auto d = input("d");
  output(BoolExpr::And(BoolExpr::Var(100), d[0]), BoolExpr::And(BoolExpr::Var(100), d[1]));
  output(d[0], d[1]);
  EXPECT_THAT(check().proved, ElementsAre(false, true));
}

}  // namespace
}  // namespace KEPLER_FORMAL::SEC
