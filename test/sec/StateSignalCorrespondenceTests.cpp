// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <random>
#include <unordered_map>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "BoolExprCache.h"
#include "proof/StateSignalCorrespondence.h"

namespace KEPLER_FORMAL::SEC {
namespace {

using ::testing::ElementsAre;

BoolExpr* var(size_t symbol) { return BoolExpr::Var(symbol); }
BoolExpr* inv(BoolExpr* a) { return BoolExpr::Not(a); }
BoolExpr* mux(BoolExpr* select, BoolExpr* ifTrue, BoolExpr* ifFalse) {
  return BoolExpr::Or(BoolExpr::And(select, ifTrue), BoolExpr::And(inv(select), ifFalse));
}

// A design pair in 0/1. Every register is one symbol; its other rail is the
// symbol after it, so that a boot value can be given.
struct Pair {
  KInductionProblem problem;
  StateSignalInput input;

  void addRegister(size_t symbol, bool secondDesign, BoolExpr* next) {
    (secondDesign ? problem.state1Symbols : problem.state0Symbols).push_back(symbol);
    problem.dualRailStatePairs.push_back({symbol, symbol + 1});
    input.transitions.emplace_back(symbol, next);
  }
  void bootsAt(size_t symbol, bool value) {
    problem.initialStateAssignments.emplace_back(symbol, value);
    problem.initialStateAssignments.emplace_back(symbol + 1, !value);
  }
  void addOutput(BoolExpr* first, BoolExpr* second) {
    problem.observedOutputExprs0.push_back(first);
    problem.observedOutputExprs1.push_back(second);
    input.outputs.emplace_back(first, second);
  }
  StateSignalResult prove(Config::SolverType solver = Config::SolverType::KISSAT,
                          const StateSignalLimits& limits = {}) {
    std::sort(input.transitions.begin(), input.transitions.end(),
              [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });
    return proveStateSignalCorrespondence(problem, input, solver, limits);
  }
};

class StateSignalCorrespondenceTests : public ::testing::Test {
 protected:
  void TearDown() override { BoolExprCache::destroy(); }

  // A two-bit counter with an enable in each design, written in two shapes.
  // With `step2` the second design counts up by two.
  //   10, 12: the bits of design 1   20, 22: of design 2   30: enable
  static Pair counters(bool step2) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* enable = var(30);
    BoolExpr* a0 = var(10);
    BoolExpr* a1 = var(12);
    pair.addRegister(10, false, BoolExpr::Xor(a0, enable));
    pair.addRegister(12, false, BoolExpr::Xor(a1, BoolExpr::And(a0, enable)));
    BoolExpr* b0 = var(20);
    BoolExpr* b1 = var(22);
    if (step2) {
      pair.addRegister(20, true, b0);
      pair.addRegister(22, true, mux(enable, inv(b1), b1));
    } else {
      pair.addRegister(20, true, mux(enable, inv(b0), b0));
      pair.addRegister(22, true, mux(enable, mux(b0, inv(b1), b1), b1));
    }
    pair.addOutput(a0, b0);
    pair.addOutput(a1, b1);
    return pair;
  }

  // A register per design that keeps its value, each the output of its design.
  //   10: design 1   20: design 2
  static Pair heldBits() {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    pair.addRegister(10, false, var(10));
    pair.addRegister(20, true, var(20));
    pair.addOutput(var(10), var(20));
    return pair;
  }
};

TEST_F(StateSignalCorrespondenceTests, ProvesTwoShapesOfOneMachineWithNoBootValue) {
  for (const auto solver : {Config::SolverType::KISSAT, Config::SolverType::CADICAL}) {
    Pair pair = counters(/*step2=*/false);
    const auto result = pair.prove(solver);
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(true, true));
    EXPECT_EQ(result.registers, 4u);
    EXPECT_GE(result.rounds, 1u);
    // No register has a boot value: the start state of the proof chooses all.
    EXPECT_EQ(result.chosenStartBits, 4u);
  }
}

TEST_F(StateSignalCorrespondenceTests, TakesNoDataReadFromAMemory) {
  // The low bits hold data read from a memory: the relation has neither them nor
  // what follows from them. As bits of the memory they take part like any register.
  Pair read = counters(/*step2=*/false);
  read.problem.memoryReadData = {10, 11, 20, 21};
  EXPECT_THAT(read.prove().provedOutputs, ElementsAre(false, false));
  Pair cells = counters(/*step2=*/false);
  cells.problem.memoryCells = {10, 11, 20, 21};
  EXPECT_THAT(cells.prove().provedOutputs, ElementsAre(true, true));
}

TEST_F(StateSignalCorrespondenceTests, LeavesOutputsOfDifferentMachinesOpen) {
  Pair pair = counters(/*step2=*/true);
  const auto result = pair.prove();
  // The low bits never change in the second design and count in the first;
  // the high bits toggle on different conditions.
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false));
}

TEST_F(StateSignalCorrespondenceTests, LeavesAnOutputDelayedByACycleOpen) {
  // Design 1 registers the input once, design 2 twice.
  //   10: design 1   20, 22: the two stages of design 2   30: the input
  for (const bool xBoot : {false, true}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    pair.addRegister(10, false, var(30));
    pair.addRegister(20, true, var(22));
    pair.addRegister(22, true, var(30));
    pair.addOutput(var(10), var(20));
    if (xBoot) {
      // Both rails set: an unknown value, given as a boot value.
      for (const size_t symbol : {10, 11, 20, 21, 22, 23}) {
        pair.problem.initialStateAssignments.emplace_back(symbol, true);
      }
    }
    const auto result = pair.prove();
    EXPECT_THAT(result.provedOutputs, ElementsAre(false));
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, KnownBootValuesThatDifferLeaveTheOutputOpen) {
  Pair pair = heldBits();
  pair.bootsAt(10, false);
  pair.bootsAt(20, true);
  const auto result = pair.prove();
  // The outputs are a known 0 against a known 1 from the first cycle on.
  EXPECT_THAT(result.provedOutputs, ElementsAre(false));
}

TEST_F(StateSignalCorrespondenceTests, KnownBootValuesThatAgreeAreKept) {
  for (const bool value : {false, true}) {
    Pair pair = heldBits();
    pair.bootsAt(10, value);
    pair.bootsAt(20, value);
    const auto result = pair.prove();
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(true));
    EXPECT_EQ(result.chosenStartBits, 0u);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, ReadsABootValueOfARegisterNamedByItsSecondRail) {
  // The register of design 2 is the second symbol of its pair of rails. Its
  // boot value is the value that symbol has: the output is proved where that
  // is the boot value of design 1 and left open where it is not.
  //   10: design 1, with 11   20: design 2, the second rail of 21
  for (const bool value : {false, true}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    pair.addRegister(10, false, var(10));
    pair.bootsAt(10, true);
    pair.problem.state1Symbols.push_back(20);
    pair.problem.dualRailStatePairs.push_back({21, 20});
    pair.input.transitions.emplace_back(20, var(20));
    pair.problem.initialStateAssignments.emplace_back(20, value);
    pair.problem.initialStateAssignments.emplace_back(21, !value);
    pair.addOutput(var(10), var(20));
    const auto result = pair.prove();
    EXPECT_THAT(result.provedOutputs, ElementsAre(value));
    EXPECT_EQ(result.chosenStartBits, 0u);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, RegisterUnknownAtBootStartsAtZero) {
  // One output is a known value and the other is unknown for ever: no cycle
  // has a known 0 against a known 1. The start state gives the unknown
  // register a 0, so the output is proved where its partner boots at 0 and
  // left to the engines where it boots at 1.
  for (const bool value : {false, true}) {
    Pair pair = heldBits();
    pair.bootsAt(10, value);
    const auto result = pair.prove();
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(!value));
    EXPECT_EQ(result.chosenStartBits, 1u);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, RelatesARegisterToTheComplementOfAnother) {
  // Design 2 keeps the complement of the bit and inverts it at the output.
  //   10: design 1   20: design 2   30: data, 31: load
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, mux(var(31), var(30), var(10)));
  pair.addRegister(20, true, mux(var(31), inv(var(30)), var(20)));
  pair.addOutput(var(10), inv(var(20)));
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true));
}

TEST_F(StateSignalCorrespondenceTests, RelatesARegisterToLogicOfTheOtherDesign) {
  // Design 1 registers the conjunction of two inputs; design 2 registers the
  // inputs and forms the conjunction after them. The conjunction of design 2
  // stands for the register design 2 lacks, also when no logic over a few
  // registers takes part in the relation.
  //   10: design 1   20, 22: design 2   30, 31: inputs
  for (const size_t support : {size_t{6}, size_t{0}}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    pair.addRegister(10, false, BoolExpr::And(var(30), var(31)));
    pair.addRegister(20, true, var(30));
    pair.addRegister(22, true, var(31));
    pair.addOutput(var(10), BoolExpr::And(var(20), var(22)));
    StateSignalLimits limits;
    limits.relationSupport = support;
    const auto result = pair.prove(Config::SolverType::KISSAT, limits);
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(true));
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, UsesTheCodesARegisterNeverHolds) {
  // Design 1 walks a one-hot ring of three bits, design 2 counts 0, 1, 2 in
  // two bits; a reset input puts both at their first state. The two agree
  // only on the codes they hold: the ring on its three one-hot codes, the
  // counter below 3. Without the names of the registers no code is looked
  // for; the logic that reads the counter as 2 then says that it is never 3,
  // where logic takes part in the relation.
  //   10, 12, 14: the ring   20, 22: the counter   30: reset
  for (const auto [named, support] :
       {std::pair{true, 0}, std::pair{false, 0}, std::pair{true, 6}, std::pair{false, 6}}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* reset = var(30);
    pair.addRegister(10, false, BoolExpr::Or(reset, var(14)));
    pair.addRegister(12, false, BoolExpr::And(inv(reset), var(10)));
    pair.addRegister(14, false, BoolExpr::And(inv(reset), var(12)));
    BoolExpr* c0 = var(20);
    BoolExpr* c1 = var(22);
    // 0 -> 1 -> 2 -> 0, and 3 -> 0.
    pair.addRegister(20, true, BoolExpr::And(inv(reset), BoolExpr::And(inv(c0), inv(c1))));
    pair.addRegister(22, true, BoolExpr::And(inv(reset), BoolExpr::And(c0, inv(c1))));
    pair.addOutput(var(14), BoolExpr::And(c1, inv(c0)));
    if (named) {
      pair.input.namedRegisters = {{10, 12, 14}, {20, 22}};
    }
    StateSignalLimits limits;
    limits.relationSupport = support;
    const auto result = pair.prove(Config::SolverType::KISSAT, limits);
    EXPECT_THAT(result.provedOutputs, ElementsAre(named || support != 0));
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, ProvesTheOutputsThatAgreeAndLeavesTheOthers) {
  // The first output is the bit in both designs; the second is the bit in
  // one and its complement in the other.
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, var(30));
  pair.addRegister(20, true, var(30));
  pair.addOutput(var(10), var(20));
  pair.addOutput(var(10), inv(var(20)));
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, false));
}

TEST_F(StateSignalCorrespondenceTests, SkipsOutputsProvedBeforeAndOutputsOfOneDesign) {
  Pair pair = counters(/*step2=*/false);
  pair.problem.structurallyProvedOutputs = {true, false};
  pair.addOutput(var(10), nullptr);
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, true, false));
}

TEST_F(StateSignalCorrespondenceTests, GivesUpOnLogicLargerThanTheLimit) {
  Pair pair = counters(/*step2=*/false);
  StateSignalLimits limits;
  limits.nodes = 4;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_FALSE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false));
}

TEST_F(StateSignalCorrespondenceTests, GivesUpWhenTheRoundsRunOut) {
  Pair pair = counters(/*step2=*/false);
  StateSignalLimits limits;
  limits.rounds = 0;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_FALSE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false));
}

TEST_F(StateSignalCorrespondenceTests, RegistersNoResetReachesStartEqual) {
  // Both designs leave a first state at the reset and never come back to it;
  // in it they load their data registers. Design 1 keeps the state in one
  // bit, 0 for the first state; design 2 in two one-hot bits. With every
  // register at 0 design 1 is in its first state and design 2 in none, so a
  // 0/1 run from there loads the data of design 1 only and the data registers
  // differ from then on. With the registers unknown before the reset, the
  // data stays unknown in both designs.
  //   10: the state of design 1   12..22: its data
  //   40, 42: the state of design 2   44..54: its data
  //   30: reset   60..70: the data inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* reset = var(30);
  pair.addRegister(10, false, BoolExpr::Or(reset, var(10)));
  pair.addRegister(40, true, BoolExpr::And(inv(reset), var(40)));
  pair.addRegister(42, true, BoolExpr::Or(reset, var(42)));
  for (size_t i = 0; i < 6; ++i) {
    BoolExpr* data = var(60 + 2 * i);
    pair.addRegister(12 + 2 * i, false, mux(var(10), var(12 + 2 * i), data));
    pair.addRegister(44 + 2 * i, true, mux(var(40), data, var(44 + 2 * i)));
    pair.addOutput(var(12 + 2 * i), var(44 + 2 * i));
  }
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ::testing::Each(true));
}

// The product of two numbers, row by row over the bits of the second.
std::vector<BoolExpr*> productOf(const std::vector<BoolExpr*>& a, const std::vector<BoolExpr*>& b) {
  std::vector<BoolExpr*> sum(a.size() + b.size(), BoolExpr::createFalse());
  for (size_t j = 0; j < b.size(); ++j) {
    BoolExpr* carry = BoolExpr::createFalse();
    for (size_t i = 0; i < a.size(); ++i) {
      BoolExpr* term = BoolExpr::And(a[i], b[j]);
      BoolExpr* both = BoolExpr::Xor(sum[i + j], term);
      BoolExpr* next = BoolExpr::Or(BoolExpr::And(sum[i + j], term), BoolExpr::And(carry, both));
      sum[i + j] = BoolExpr::Xor(both, carry);
      carry = next;
    }
    sum[j + a.size()] = carry;
  }
  return sum;
}

// Twenty inputs that are 1 and 0 in turn, from the symbol `first` on: random
// values do not show it. With `fromLast` the same function is built from the
// last input on.
BoolExpr* rareInputs(size_t first, bool fromLast) {
  std::vector<BoolExpr*> bits;
  for (size_t i = 0; i < 20; ++i) bits.push_back(i % 2 == 0 ? var(first + 2 * i) : inv(var(first + 2 * i)));
  if (fromLast) std::reverse(bits.begin(), bits.end());
  BoolExpr* all = bits.front();
  for (size_t i = 1; i < bits.size(); ++i) all = fromLast ? BoolExpr::And(bits[i], all) : BoolExpr::And(all, bits[i]);
  return all;
}

TEST_F(StateSignalCorrespondenceTests, LogicThatStaysAtZeroIsPartOfTheRelation) {
  // A machine of four states: idle, run, wait and one that only rare inputs
  // lead to, in which the data register loads. Design 1 holds the state as a
  // number in two bits, design 2 in four one-hot bits. Until the rare inputs
  // come, the fourth one-hot bit is 0 and so is the logic of design 1 that
  // reads its state as the fourth: with the bit alone at 0, design 1 could be
  // in the fourth state while design 2 is in none, and the data registers
  // would come apart. That is what happens with no logic in the relation.
  //   10, 12: the state of design 1   14: its data
  //   40..46: the state of design 2   48: its data
  //   30: reset   32: go   34: the data input   60..98: rare inputs
  for (const size_t support : {size_t{0}, size_t{6}}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* reset = var(30);
    BoolExpr* go = var(32);
    BoolExpr* low = var(10);
    BoolExpr* high = var(12);
    BoolExpr* idle = BoolExpr::And(inv(high), inv(low));
    BoolExpr* run = BoolExpr::And(inv(high), low);
    BoolExpr* wait = BoolExpr::And(high, inv(low));
    BoolExpr* fourth = BoolExpr::And(high, low);
    BoolExpr* rare = rareInputs(60, false);
    pair.addRegister(10, false,
                     BoolExpr::And(inv(reset), BoolExpr::Or(BoolExpr::And(idle, go), BoolExpr::And(wait, rare))));
    pair.addRegister(12, false, BoolExpr::And(inv(reset), BoolExpr::Or(run, BoolExpr::And(wait, rare))));
    pair.addRegister(14, false, mux(fourth, var(34), var(14)));
    BoolExpr* rareAgain = rareInputs(60, true);
    pair.addRegister(40, true,
                     BoolExpr::Or(BoolExpr::Or(reset, BoolExpr::And(var(40), inv(go))),
                                  BoolExpr::Or(BoolExpr::And(var(44), inv(rareAgain)), var(46))));
    pair.addRegister(42, true, BoolExpr::And(inv(reset), BoolExpr::And(var(40), go)));
    pair.addRegister(44, true, BoolExpr::And(inv(reset), var(42)));
    pair.addRegister(46, true, BoolExpr::And(inv(reset), BoolExpr::And(var(44), rareAgain)));
    pair.addRegister(48, true, mux(var(46), var(34), var(48)));
    pair.addOutput(var(14), var(48));
    StateSignalLimits limits;
    limits.relationSupport = support;
    const auto result = pair.prove(Config::SolverType::KISSAT, limits);
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(support != 0));
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, LogicOfTheRelationIsProvedLikeARegister) {
  // Design 1 registers two inputs, and in a third register their
  // conjunction; the third register is also set when two input numbers of
  // sixteen bits multiply to a given number, the product of two primes. Until
  // then the conjunction of the first two registers has the value of the
  // third: it is logic in the class of a register, and no register is in the
  // class of another. No simulation shows the two factors, and with one
  // conflict the pass over all signals does not find them. The next value of
  // the logic is asked like that of a register: what stays undecided is asked
  // again with more conflicts, and leaves its class when it is found to
  // differ or stays undecided. So the output stays open.
  //   10, 12: the two registers   14: the third   20: design 2, always 0
  //   30, 32: inputs   300.., 400..: the two input numbers
  constexpr size_t kBits = 16;
  constexpr uint64_t kProduct = uint64_t{65521} * 65519;
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  std::vector<BoolExpr*> first, second;
  for (size_t bit = 0; bit < kBits; ++bit) {
    first.push_back(var(300 + 2 * bit));
    second.push_back(var(400 + 2 * bit));
  }
  const auto product = productOf(first, second);
  BoolExpr* hit = BoolExpr::createTrue();
  for (size_t bit = 0; bit < product.size(); ++bit) {
    hit = BoolExpr::And(hit, ((kProduct >> bit) & 1) != 0 ? product[bit] : inv(product[bit]));
  }
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, var(32));
  pair.addRegister(14, false, BoolExpr::Or(BoolExpr::And(var(30), var(32)), hit));
  pair.addRegister(20, true, BoolExpr::createFalse());
  pair.bootsAt(20, false);
  pair.addOutput(BoolExpr::Xor(BoolExpr::And(var(10), var(12)), var(14)), var(20));
  StateSignalLimits limits;
  limits.sweepConflicts = 1;
  limits.checkConflicts = 20000;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false));
}

TEST_F(StateSignalCorrespondenceTests, AnUndecidedQuestionOnTheWholeRelationIsNotAnEqualAnswer) {
  // The registers `a` and `b` are never both 1: `b` loads an input only when
  // the input of `a` is 0. The relation says so in one place only: logic
  // over `a`, `b` and a register `t` that is `t` unless both are 1 is in the
  // class of `t`. The register `s` loads what `l` loads, inverted when
  //   ((a and input) or first) and (b or second),
  // where `first` and `second` say that two input numbers of 32 bits
  // multiply to one of two given numbers with mixed bits, which a few
  // hundred conflicts do not find. The two halves select in turn, so that
  // no signal of the logic is the whole condition. The question on what `s`
  // loads reads `a` and `b` but not `t`: it finds the state with both at 1,
  // which is no state of the relation, and is asked again with the whole
  // relation. There only the factors are left: the answer is "not decided",
  // `s` leaves the class of `l`, and its output stays open. The logic of
  // `t` is proved: a state in which `t` cannot follow its logic is no state
  // of the relation.
  //   10: a   12: b   14: t   16: l   18: s   110: t of design 2   112: l of
  //   design 2   30, 32: inputs of a and b   34: of t   36: of l and s
  //   38: the input of the first way   300.., 400..: the two input numbers
  constexpr size_t kBits = 32;
  constexpr uint64_t kFirst = uint64_t{2654435761} * 3266489917;
  constexpr uint64_t kSecond = uint64_t{2246822519} * 668265263;
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  std::vector<BoolExpr*> left, right;
  for (size_t bit = 0; bit < kBits; ++bit) {
    left.push_back(var(300 + 2 * bit));
    right.push_back(var(400 + 2 * bit));
  }
  const auto product = productOf(left, right);
  BoolExpr* first = BoolExpr::createTrue();
  BoolExpr* second = BoolExpr::createTrue();
  for (size_t bit = 0; bit < product.size(); ++bit) {
    first = BoolExpr::And(first, ((kFirst >> bit) & 1) != 0 ? product[bit] : inv(product[bit]));
    second = BoolExpr::And(second, ((kSecond >> bit) & 1) != 0 ? product[bit] : inv(product[bit]));
  }
  BoolExpr* selects = BoolExpr::Or(BoolExpr::And(var(10), var(38)), first);
  BoolExpr* inverted = BoolExpr::Xor(var(36), BoolExpr::Or(var(12), second));
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, BoolExpr::And(var(32), inv(var(30))));
  pair.addRegister(14, false, var(34));
  pair.addRegister(16, false, var(36));
  pair.addRegister(18, false, BoolExpr::Or(BoolExpr::And(selects, inverted), BoolExpr::And(inv(selects), var(36))));
  pair.addRegister(110, true, var(34));
  pair.addRegister(112, true, var(36));
  // `t` unless `a` and `b` are both 1, without their conjunction as a part.
  pair.addOutput(BoolExpr::Or(BoolExpr::And(var(10), BoolExpr::Xor(var(12), var(14))),
                              BoolExpr::And(inv(var(10)), var(14))),
                 var(110));
  pair.addOutput(var(16), var(112));
  pair.addOutput(var(18), var(112));
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = 300;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, true, false));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterARegisterOfTheLogicLeftItsClass) {
  // The registers `a` of the two designs load the same data, until rare
  // inputs come while a register `q` of design 2 is 1, which other rare
  // inputs set. A second register per
  // design stores logic that reads `a` and other rare inputs: the two are
  // equal, in different shapes, as long as the registers `a` are. A round
  // finds that with the two `a` in one class, and the same round takes them
  // apart. The answer does not stand in the round after it, and the output
  // is open. `q` boots at 0: a register that keeps a 1 and has no boot value
  // starts at 1, and then no round sees the two `a` in one class.
  //   10: a   12: the second register of design 1   20, 22: of design 2
  //   24: q   30: the data   40..78, 80..118, 120..158: rare inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, BoolExpr::And(var(10), rareInputs(80, false)));
  pair.addRegister(20, true, BoolExpr::Xor(var(30), BoolExpr::And(rareInputs(40, false), var(24))));
  pair.addRegister(22, true, BoolExpr::And(var(20), BoolExpr::Or(rareInputs(80, true), inv(var(20)))));
  pair.addRegister(24, true, BoolExpr::Or(var(24), rareInputs(120, false)));
  pair.bootsAt(24, false);
  pair.addOutput(var(12), var(22));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false));
}

TEST_F(StateSignalCorrespondenceTests, EndsWithARoundThatKeepsNoAnswer) {
  // The registers `a` of the two designs leave their class as in the test
  // above, which takes a second round. Two more registers load one function of
  // the inputs in two shapes: that question is the same in every round, so the
  // second one keeps its answer, and one more round asks it again.
  //   10, 20: a   24: q   12, 22: the other two   30, 32: data
  //   40..78, 80..118, 120..158: rare inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, BoolExpr::And(var(32), rareInputs(80, false)));
  pair.addRegister(20, true, BoolExpr::Xor(var(30), BoolExpr::And(rareInputs(40, false), var(24))));
  pair.addRegister(22, true, BoolExpr::And(var(32), BoolExpr::Or(rareInputs(80, true), inv(var(32)))));
  pair.addRegister(24, true, BoolExpr::Or(var(24), rareInputs(120, false)));
  pair.bootsAt(24, false);
  pair.addOutput(var(10), var(20));
  pair.addOutput(var(12), var(22));
  const auto result = pair.prove();
  EXPECT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, true));
  EXPECT_EQ(result.fullRounds, 1u);
  EXPECT_GE(result.rounds, 3u);
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterLogicLeftTheClassOfARegister) {
  // Design 1 has a register `p` for the AND of two registers, which design 2
  // computes: the two agree, until rare inputs come while a register `q` is
  // 1, which other rare inputs set. Logic that reads `p` in design 1 and the two registers in design 2 is
  // equal while `p` and the AND are in one class. A round finds that, and the
  // same round takes the AND out of the class. No register has changed its
  // class then, but the answer does not stand in the round after it, and the
  // outputs are open.
  //   10, 12: the two registers   14: p   16: the last register of design 1
  //   18: q   20, 22, 24: of design 2   30, 32: the data
  //   40..78, 80..118, 120..158: rare inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, var(32));
  pair.addRegister(14, false,
                   BoolExpr::Xor(BoolExpr::And(var(30), var(32)), BoolExpr::And(rareInputs(40, false), var(18))));
  pair.addRegister(16, false, BoolExpr::And(var(14), rareInputs(80, false)));
  pair.addRegister(18, false, BoolExpr::Or(var(18), rareInputs(120, false)));
  pair.bootsAt(18, false);
  pair.addRegister(20, true, var(30));
  pair.addRegister(22, true, var(32));
  pair.addRegister(24, true, BoolExpr::And(var(20), BoolExpr::And(var(22), rareInputs(80, true))));
  pair.addOutput(var(14), BoolExpr::And(var(20), var(22)));
  pair.addOutput(var(16), var(24));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterLogicLeftTheClassOfTheRegisterAnotherStandsFor) {
  // As the test before, with a second register `p2` that stores what `p`
  // stores, and with a second copy of the two registers in design 2. The
  // last registers read `p2` and the copies only. None of these was in a
  // class with logic or is read by such logic, but each stands for a register
  // that was: the answer does not stand either, and the outputs are open.
  //   10, 12: the two registers   14: p   16: p2   18: q   26: the last
  //   register of design 1   20, 22, 24: of design 2   160, 162: the copies
  //   30, 32: the data   40..78, 80..118, 120..158: rare inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* stored = BoolExpr::Xor(BoolExpr::And(var(30), var(32)), BoolExpr::And(rareInputs(40, false), var(18)));
  pair.addRegister(10, false, var(30));
  pair.addRegister(12, false, var(32));
  pair.addRegister(14, false, stored);
  pair.addRegister(16, false, stored);
  pair.addRegister(18, false, BoolExpr::Or(var(18), rareInputs(120, false)));
  pair.bootsAt(18, false);
  pair.addRegister(26, false, BoolExpr::And(var(16), rareInputs(80, false)));
  pair.addRegister(20, true, var(30));
  pair.addRegister(22, true, var(32));
  pair.addRegister(160, true, var(30));
  pair.addRegister(162, true, var(32));
  pair.addRegister(24, true, BoolExpr::And(var(160), BoolExpr::And(var(162), rareInputs(80, true))));
  pair.addOutput(var(14), BoolExpr::And(var(20), var(22)));
  pair.addOutput(var(26), var(24));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false));
}

// The cases below share one plan. A register `q` per design is set by rare
// inputs and stays set; while it is 0 something holds between registers, and
// once it is 1 other rare inputs break it. The last registers `x` and `y`
// are equal only while that holds. A round finds them equal, the same round
// takes away what made them so, and every register they read keeps its
// class: the answer must not stand in the round after it.
//   300..306: data   400..438, 440..478, 480..518, 520..558: rare inputs

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterPartOfTheLogicLeftTheClassOfARegister) {
  // The class of the register `p` holds three signals: an AND of design 2,
  // which stays, and an XOR of two registers in each design, which both
  // leave. `x` and `y` read the two pairs only, `y` in another shape.
  //   14: p   16, 18: the pair of design 1   20: q   22: x
  //   100, 102: the pair of design 2   104: q   106: y   108, 110: the AND
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* both = BoolExpr::And(var(300), var(302));
  pair.addRegister(14, false, both);
  pair.addRegister(16, false, var(304));
  pair.addRegister(18, false,
                   BoolExpr::Xor(BoolExpr::Xor(var(304), both), BoolExpr::And(rareInputs(400, false), var(20))));
  pair.addRegister(20, false, BoolExpr::Or(var(20), rareInputs(480, false)));
  pair.bootsAt(20, false);
  pair.addRegister(22, false, BoolExpr::And(BoolExpr::Xor(var(16), var(18)), rareInputs(440, false)));
  pair.addRegister(100, true, var(306));
  pair.addRegister(102, true,
                   BoolExpr::Xor(BoolExpr::Xor(var(306), both), BoolExpr::And(rareInputs(520, false), var(104))));
  pair.addRegister(104, true, BoolExpr::Or(var(104), rareInputs(480, true)));
  pair.bootsAt(104, false);
  pair.addRegister(106, true,
                   BoolExpr::Or(BoolExpr::And(BoolExpr::And(var(100), rareInputs(440, true)), inv(var(102))),
                                BoolExpr::And(BoolExpr::And(inv(var(100)), rareInputs(440, true)), var(102))));
  pair.addRegister(108, true, var(300));
  pair.addRegister(110, true, var(302));
  pair.addOutput(var(14), BoolExpr::And(var(108), var(110)));
  pair.addOutput(var(14), BoolExpr::Xor(var(100), var(102)));
  pair.addOutput(var(22), var(106));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, false, false));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterLogicLeftTheClassesOfTwoRegisters) {
  // Design 1 has a register for the AND and one for the OR of two registers
  // of design 2: the first is never 1 while the second is 0. Both signals
  // leave their class in one round. `x` and `y` read the two registers and
  // not what the signals read.
  //   14: the AND   16: the OR   20: q   22: x
  //   100: the AND again   104: q   106: y   108, 110: the two registers
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* both = BoolExpr::And(var(300), var(302));
  pair.addRegister(14, false, BoolExpr::Xor(both, BoolExpr::And(rareInputs(400, false), var(20))));
  pair.addRegister(16, false,
                   BoolExpr::Xor(BoolExpr::Or(var(300), var(302)), BoolExpr::And(rareInputs(520, false), var(20))));
  pair.addRegister(20, false, BoolExpr::Or(var(20), rareInputs(480, false)));
  pair.bootsAt(20, false);
  pair.addRegister(22, false, BoolExpr::And(BoolExpr::And(var(14), rareInputs(440, false)), var(16)));
  pair.addRegister(100, true, BoolExpr::Xor(both, BoolExpr::And(rareInputs(400, true), var(104))));
  pair.addRegister(104, true, BoolExpr::Or(var(104), rareInputs(480, true)));
  pair.bootsAt(104, false);
  pair.addRegister(106, true, BoolExpr::And(var(100), rareInputs(440, true)));
  pair.addRegister(108, true, var(300));
  pair.addRegister(110, true, var(302));
  pair.addOutput(var(14), BoolExpr::And(var(108), var(110)));
  pair.addOutput(var(16), BoolExpr::Or(var(108), var(110)));
  pair.addOutput(var(22), var(106));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, false, false));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterLogicLeftTheClassOfTheConstant) {
  // Two registers `a` and `b` of design 2 are never 1 together, and their
  // AND leaves the class of the constant. Design 1 has a register for `a`
  // AND `c` and one for NOT `b` AND `c`, which stay in their classes: the
  // first is never 1 while the second is 0. `x` and `y` read these two only,
  // which the lost signal reaches through the signals that stay.
  //   14, 16: the two registers   20: q   22: x   100: the first again
  //   104: q   106: y   108: a   110: b   112: c
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  const auto nextB = [](bool fromLast, size_t q) {
    return BoolExpr::Or(BoolExpr::And(inv(var(300)), var(302)), BoolExpr::And(rareInputs(400, fromLast), var(q)));
  };
  pair.addRegister(14, false, BoolExpr::And(var(300), var(304)));
  pair.addRegister(16, false, BoolExpr::And(inv(nextB(false, 20)), var(304)));
  pair.addRegister(20, false, BoolExpr::Or(var(20), rareInputs(480, false)));
  pair.bootsAt(20, false);
  pair.addRegister(22, false, BoolExpr::And(BoolExpr::And(var(14), rareInputs(440, false)), var(16)));
  pair.addRegister(100, true, BoolExpr::And(var(300), var(304)));
  pair.addRegister(104, true, BoolExpr::Or(var(104), rareInputs(480, true)));
  pair.bootsAt(104, false);
  pair.addRegister(106, true, BoolExpr::And(var(100), rareInputs(440, true)));
  pair.addRegister(108, true, var(300));
  pair.addRegister(110, true, nextB(true, 104));
  pair.addRegister(112, true, var(304));
  pair.addOutput(var(14), BoolExpr::And(var(108), var(112)));
  pair.addOutput(var(16), BoolExpr::And(inv(var(110)), var(112)));
  pair.addOutput(var(22), var(106));
  // The last output has the AND of `a` and `b` among its signals.
  pair.addOutput(var(14), BoolExpr::Or(BoolExpr::And(var(108), var(112)),
                                       BoolExpr::And(BoolExpr::And(var(108), var(110)), var(306))));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, true, false, false));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterARegisterOfLogicInAClassLeftItsOwn) {
  // Design 1 has a register for the AND of two registers of design 2, and
  // the AND stays in its class. The first of the two is in a class with two
  // more registers and leaves it. `y` reads one that stays there.
  //   10: the first of that class   14: the AND   20: q   22: x
  //   104: q   106: y   108, 110: the two registers   118: stays with 10
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, var(300));
  pair.addRegister(14, false,
                   BoolExpr::And(BoolExpr::Xor(var(300), BoolExpr::And(rareInputs(400, false), var(20))), var(302)));
  pair.addRegister(20, false, BoolExpr::Or(var(20), rareInputs(480, false)));
  pair.bootsAt(20, false);
  pair.addRegister(22, false, BoolExpr::And(var(14), rareInputs(440, false)));
  pair.addRegister(104, true, BoolExpr::Or(var(104), rareInputs(480, true)));
  pair.bootsAt(104, false);
  pair.addRegister(106, true, BoolExpr::And(BoolExpr::And(var(118), rareInputs(440, true)), var(110)));
  pair.addRegister(108, true, BoolExpr::Xor(var(300), BoolExpr::And(rareInputs(400, true), var(104))));
  pair.addRegister(110, true, var(302));
  pair.addRegister(118, true, var(300));
  pair.addOutput(var(14), BoolExpr::And(var(108), var(110)));
  pair.addOutput(var(22), var(106));
  pair.addOutput(var(10), var(118));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, false, true));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterARegisterOfLogicAtTheConstantLeftItsClass) {
  // Two registers of design 2 are never 1 together, and their AND stays in
  // the class of the constant. The first of the two is in a class with a
  // register of each design, which rare inputs set, and leaves it. `x` and
  // `y` read the registers that stay there.
  //   10: the first of that class   12: the second register again   20: q
  //   22: x   104: q   106: y   108, 110: the two registers
  //   118: stays with 10
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* second = BoolExpr::And(inv(var(300)), var(302));
  pair.addRegister(10, false, BoolExpr::Or(var(300), BoolExpr::And(rareInputs(400, false), var(20))));
  pair.addRegister(12, false, second);
  pair.addRegister(20, false, BoolExpr::Or(var(20), rareInputs(480, false)));
  pair.bootsAt(20, false);
  pair.addRegister(22, false, BoolExpr::And(BoolExpr::And(var(10), rareInputs(440, false)), inv(var(12))));
  pair.addRegister(104, true, BoolExpr::Or(var(104), rareInputs(480, true)));
  pair.bootsAt(104, false);
  pair.addRegister(106, true, BoolExpr::And(var(118), rareInputs(440, true)));
  pair.addRegister(108, true, var(300));
  pair.addRegister(110, true, second);
  pair.addRegister(118, true, BoolExpr::Or(var(300), BoolExpr::And(rareInputs(400, true), var(104))));
  pair.addOutput(var(22), var(106));
  // The last output has the AND of the two registers among its signals.
  pair.addOutput(var(12), BoolExpr::Or(var(110), BoolExpr::And(BoolExpr::And(var(108), var(110)), var(306))));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false, true));
}

TEST_F(StateSignalCorrespondenceTests, AsksAgainAfterARegisterWithUnusedCodesLeftItsClass) {
  // Design 2 counts 0, 1, 2 in two named bits and never holds 3. Design 1
  // has the same counter and a third register that follows its second bit
  // until rare inputs come: it is the first of the class of that bit, and
  // the bit of design 2 leaves it. `x` reads the third register and the
  // first bit, which are never 1 together only as long as the third register
  // stands for the bit. No logic takes part in the relation here.
  //   10, 14: the counter of design 1   12: the third register   16: q
  //   18: x   20, 22: the counter of design 2   24: y   300: reset
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* reset = var(300);
  const auto first = [&](size_t bit0, size_t bit1) {
    return BoolExpr::And(inv(reset), BoolExpr::And(inv(var(bit0)), inv(var(bit1))));
  };
  const auto second = [&](size_t bit0, size_t bit1) {
    return BoolExpr::And(inv(reset), BoolExpr::And(var(bit0), inv(var(bit1))));
  };
  pair.addRegister(10, false, first(10, 14));
  pair.addRegister(12, false, BoolExpr::Xor(second(10, 14), BoolExpr::And(rareInputs(400, false), var(16))));
  pair.addRegister(14, false, second(10, 14));
  pair.addRegister(16, false, BoolExpr::Or(var(16), rareInputs(480, false)));
  pair.bootsAt(16, false);
  pair.addRegister(18, false, BoolExpr::And(BoolExpr::And(var(10), rareInputs(440, false)), inv(var(12))));
  pair.addRegister(20, true, first(20, 22));
  pair.addRegister(22, true, second(20, 22));
  pair.addRegister(24, true, BoolExpr::And(var(20), rareInputs(440, true)));
  pair.addOutput(var(18), var(24));
  pair.input.namedRegisters = {{20, 22}};
  StateSignalLimits limits;
  limits.relationSupport = 0;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_THAT(result.provedOutputs, ElementsAre(false));
}

TEST_F(StateSignalCorrespondenceTests, UsesWhatTheRelationSaysFarFromTheQuestion) {
  // `a` is the AND of `b` and `c` and `b` the AND of `e` and `f`: both are
  // logic in the class of a register. Design 1 reads `a` where design 2
  // reads `e`, `f` and `c`, so the two are equal only with what the relation
  // says about `a` and, one step further, about `b`, which neither reads.
  //   10: e   12: f   14: c   16: b   18: a   20, 22: hold the two ANDs
  //   24: x   110..116: e, f, c, b of design 2   120, 122: as 20, 22
  //   124: y   300..310: inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* both = BoolExpr::And(var(300), var(302));
  pair.addRegister(10, false, var(300));
  pair.addRegister(12, false, var(302));
  pair.addRegister(14, false, var(304));
  pair.addRegister(16, false, both);
  pair.addRegister(18, false, BoolExpr::And(both, var(304)));
  pair.addRegister(20, false, BoolExpr::And(BoolExpr::And(var(16), var(14)), var(306)));
  pair.addRegister(22, false, BoolExpr::And(BoolExpr::And(var(10), var(12)), var(308)));
  pair.addRegister(24, false, BoolExpr::And(var(18), var(310)));
  pair.addRegister(110, true, var(300));
  pair.addRegister(112, true, var(302));
  pair.addRegister(114, true, var(304));
  pair.addRegister(116, true, both);
  pair.addRegister(120, true, BoolExpr::And(BoolExpr::And(var(116), var(114)), var(306)));
  pair.addRegister(122, true, BoolExpr::And(BoolExpr::And(var(110), var(112)), var(308)));
  pair.addRegister(124, true, BoolExpr::And(var(110), BoolExpr::And(var(112), BoolExpr::And(var(114), var(310)))));
  pair.addOutput(var(24), var(124));
  pair.addOutput(var(20), var(120));
  pair.addOutput(var(22), var(122));
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, true, true));
}

TEST_F(StateSignalCorrespondenceTests, AsksWithTheWholeRelationWhenARegisterOutsideTheQuestionFollowsItsLogic) {
  // Two copies of one plan, one for each value the solver may give a free
  // register. `p` is the AND of two registers (the OR in the second copy),
  // and logic over `p` and `w` stays at 0. The registers `s` of the two
  // designs differ from `l` only once `k` is set, under rare inputs and one
  // value of the two registers; they read neither `p` nor `w`, nor the AND
  // itself. The state that tells them from `l` moves `p`, and with the `w`
  // of another state that breaks the logic at 0, so it is no state of the
  // relation: the question has to be asked with all of it. Then `s` of
  // both designs go into a class of their own together; otherwise each is
  // left alone and their output stays open. `k` boots at 0: with no boot
  // value it would start at 1, as a register that keeps a 1.
  //   10, 12: the two registers   14: p   16: w   18: holds the logic at 0
  //   20: l   22: s   24: k   26: holds the AND   110, 112, 120, 122, 124,
  //   126: the two registers, l, s, k and the AND of design 2
  //   50.., 150..: the second copy   300..318: inputs
  //   400.., 440..: rare inputs of s   480.., 520..: of k
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  for (const bool second : {false, true}) {
    const size_t at = second ? 40 : 0;
    const size_t in = second ? 310 : 300;
    const size_t rare = second ? 440 : 400;
    const size_t rareSet = second ? 520 : 480;
    const auto side = [second](BoolExpr* expr) { return second ? inv(expr) : expr; };
    BoolExpr* one = var(in);
    BoolExpr* two = var(in + 2);
    // First copy: p = one & two, w = one | other, and p & !w stays at 0.
    // Second: p = one | two, w = one & other, and !p & w stays at 0.
    pair.addRegister(at + 10, false, one);
    pair.addRegister(at + 12, false, two);
    pair.addRegister(at + 14, false, second ? BoolExpr::Or(one, two) : BoolExpr::And(one, two));
    pair.addRegister(at + 16, false, second ? BoolExpr::And(one, var(in + 4)) : BoolExpr::Or(one, var(in + 4)));
    pair.addRegister(at + 18, false,
                     BoolExpr::And(BoolExpr::And(side(var(at + 14)), side(inv(var(at + 16)))), var(in + 6)));
    pair.addRegister(at + 20, false, var(in + 8));
    pair.addRegister(at + 22, false,
                     BoolExpr::Or(BoolExpr::Xor(var(in + 8),
                                                BoolExpr::And(BoolExpr::And(BoolExpr::And(rareInputs(rare, false),
                                                                                          var(at + 24)),
                                                                            side(var(at + 10))),
                                                              side(var(at + 12)))),
                                  var(at + 18)));
    pair.addRegister(at + 24, false, BoolExpr::Or(var(at + 24), rareInputs(rareSet, false)));
    pair.bootsAt(at + 24, false);
    pair.addRegister(at + 26, false,
                     BoolExpr::And(BoolExpr::And(side(var(at + 10)), side(var(at + 12))), var(in + 6)));
    pair.addRegister(at + 110, true, one);
    pair.addRegister(at + 112, true, two);
    pair.addRegister(at + 120, true, var(in + 8));
    pair.addRegister(at + 122, true,
                     BoolExpr::Xor(var(in + 8),
                                   BoolExpr::And(BoolExpr::And(BoolExpr::And(rareInputs(rare, true), var(at + 124)),
                                                               side(var(at + 110))),
                                                 side(var(at + 112)))));
    pair.addRegister(at + 124, true, BoolExpr::Or(var(at + 124), rareInputs(rareSet, true)));
    pair.bootsAt(at + 124, false);
    pair.addRegister(at + 126, true,
                     BoolExpr::And(BoolExpr::And(side(var(at + 110)), var(in + 6)), side(var(at + 112))));
    pair.addOutput(var(at + 20), var(at + 120));
    pair.addOutput(var(at + 22), var(at + 122));
    pair.addOutput(var(at + 26), var(at + 126));
  }
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ::testing::Each(true));
}

// The value of a function in a state: `values` by symbol.
bool valueOf(BoolExpr* expr, const std::unordered_map<size_t, bool>& values) {
  switch (expr->getOp()) {
    case Op::VAR:
      return expr->getId() < 2 ? expr->getId() == 1 : values.at(expr->getId());
    case Op::NOT:
      return !valueOf(expr->getLeft(), values);
    case Op::AND:
      return valueOf(expr->getLeft(), values) && valueOf(expr->getRight(), values);
    case Op::OR:
      return valueOf(expr->getLeft(), values) || valueOf(expr->getRight(), values);
    default:
      return valueOf(expr->getLeft(), values) != valueOf(expr->getRight(), values);
  }
}

// The value of a function in three values: 0, 1, or 2 for unknown. Every
// operator is taken by itself, as the three-valued model of the tool does.
uint8_t knownValueOf(BoolExpr* expr, const std::unordered_map<size_t, uint8_t>& values) {
  if (expr->getOp() == Op::VAR) {
    return expr->getId() < 2 ? static_cast<uint8_t>(expr->getId()) : values.at(expr->getId());
  }
  const uint8_t a = knownValueOf(expr->getLeft(), values);
  if (expr->getOp() == Op::NOT) return a == 2 ? 2 : 1 - a;
  const uint8_t b = knownValueOf(expr->getRight(), values);
  switch (expr->getOp()) {
    case Op::AND:
      return a == 0 || b == 0 ? 0 : a == 1 && b == 1 ? 1 : 2;
    case Op::OR:
      return a == 1 || b == 1 ? 1 : a == 0 && b == 0 ? 0 : 2;
    default:
      return a == 2 || b == 2 ? 2 : a ^ b;
  }
}

TEST_F(StateSignalCorrespondenceTests, ReadsAMultiplexerWithALegUnknownForGoodAsItsOtherLeg) {
  // Design 1 registers a multiplexer between a data input and a value that is
  // unknown for good: a register without a boot value that keeps its value,
  // which is how a high-impedance value read by logic is modelled. Design 2
  // registers the data input, which is what logic synthesis leaves of such a
  // multiplexer. In three values the register of design 1 is unknown or holds
  // what that of design 2 holds, so no known 0 meets a known 1. The other
  // shapes are not such a multiplexer, and there the registers really differ.
  //   10: design 1   16: its unknown value   20: design 2
  //   30: select   32: data   34, 36: further inputs
  // A leg may stand behind its own select once more, as in a multiplexer
  // that ends in a constant: `select ? data : (not select ? unknown : 0)`.
  // The other leg is taken as it is written, which is what logic synthesis
  // leaves: `select and data` where the data stands behind its select.
  enum class Shape {
    TwoProducts,
    WithTheProductOfTheLegs,
    UnknownBehindItsSelect,
    UnknownBehindItsSelectWithTheProduct,
    DataBehindItsSelect,
    KnownAtBoot,
    Loads,
    AnotherSelect,
    AnotherProduct,
    UnknownBehindAnInput,
    UnknownInSums,
  };
  for (const Shape shape :
       {Shape::TwoProducts, Shape::WithTheProductOfTheLegs, Shape::UnknownBehindItsSelect,
        Shape::UnknownBehindItsSelectWithTheProduct, Shape::DataBehindItsSelect, Shape::KnownAtBoot, Shape::Loads,
        Shape::AnotherSelect, Shape::AnotherProduct, Shape::UnknownBehindAnInput, Shape::UnknownInSums}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* select = var(30);
    BoolExpr* data = var(32);
    BoolExpr* unknown = var(16);
    BoolExpr* loaded = mux(select, data, unknown);
    if (shape == Shape::WithTheProductOfTheLegs) {
      loaded = BoolExpr::Or(BoolExpr::Or(BoolExpr::And(inv(select), unknown), BoolExpr::And(data, unknown)),
                            BoolExpr::And(select, data));
    } else if (shape == Shape::UnknownBehindItsSelect) {
      loaded = mux(select, data, BoolExpr::And(inv(select), unknown));
    } else if (shape == Shape::UnknownBehindItsSelectWithTheProduct) {
      BoolExpr* leg = BoolExpr::And(inv(select), unknown);
      loaded = BoolExpr::Or(BoolExpr::And(select, data),
                            BoolExpr::Or(BoolExpr::And(data, leg), BoolExpr::And(inv(select), leg)));
    } else if (shape == Shape::DataBehindItsSelect) {
      loaded = mux(inv(select), unknown, BoolExpr::And(select, data));
    } else if (shape == Shape::AnotherSelect) {
      loaded = BoolExpr::Or(BoolExpr::And(select, data), BoolExpr::And(var(34), unknown));
    } else if (shape == Shape::AnotherProduct) {
      loaded = BoolExpr::Or(BoolExpr::Or(BoolExpr::And(inv(select), unknown), BoolExpr::And(var(34), var(36))),
                            BoolExpr::And(select, data));
    } else if (shape == Shape::UnknownBehindAnInput) {
      // Known 0 where neither the select nor the input is set, whatever the
      // data: no multiplexer between the data and the unknown value.
      loaded = mux(select, data, BoolExpr::And(var(34), unknown));
    } else if (shape == Shape::UnknownInSums) {
      // Known 1 where the select is set, whatever the data: the second
      // product is one of sums, each 1 there, and no product of unknown
      // values. 12 is a second unknown value.
      pair.addRegister(12, false, var(12));
      loaded = BoolExpr::Or(BoolExpr::And(select, data),
                            BoolExpr::And(BoolExpr::Or(select, unknown), BoolExpr::Or(select, var(12))));
    }
    pair.addRegister(10, false, loaded);
    pair.addRegister(16, false, shape == Shape::Loads ? var(34) : unknown);
    if (shape == Shape::KnownAtBoot) pair.bootsAt(16, false);
    pair.addRegister(20, true, shape == Shape::DataBehindItsSelect ? BoolExpr::And(select, data) : data);
    pair.addOutput(var(10), var(20));
    const auto result = pair.prove();
    EXPECT_THAT(result.provedOutputs, ElementsAre(shape < Shape::KnownAtBoot)) << "shape " << static_cast<int>(shape);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, ARegisterThatOnlyStoresAnUnknownValueIsUnknownForGood) {
  // As above, but the multiplexer of design 1 selects between the data input
  // and a register that only stores the unknown value: a pipeline stage fed
  // by a net without a driver. That register has no boot value and its next
  // value is unknown in every cycle, so it is unknown in every cycle too,
  // and logic synthesis leaves the data input. In the other shapes the
  // register is known in some cycle, and the registers 10 and 20 then hold a
  // known 0 against a known 1.
  //   10: design 1   16: its unknown value   18, 12: registers that store it
  //   20: design 2   30: select   32: data   34: a further input
  enum class Shape {
    Stores,
    StoresAsAFlopIsWritten,
    StoresTheInverse,
    StoresACopy,
    KnownAtBoot,
    StoresACopyKnownAtBoot,
    LoadsAOne,
    LoadsAOneOfTwoInputs,
    LoadsAZero,
    LoadsAnInput,
  };
  for (const Shape shape : {Shape::Stores, Shape::StoresAsAFlopIsWritten, Shape::StoresTheInverse, Shape::StoresACopy,
                            Shape::KnownAtBoot, Shape::StoresACopyKnownAtBoot, Shape::LoadsAOne,
                            Shape::LoadsAOneOfTwoInputs, Shape::LoadsAZero, Shape::LoadsAnInput}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* select = var(30);
    BoolExpr* data = var(32);
    BoolExpr* unknown = var(16);
    BoolExpr* stored = unknown;
    if (shape == Shape::StoresAsAFlopIsWritten) {
      stored = BoolExpr::Or(BoolExpr::And(var(18), unknown), unknown);
    } else if (shape == Shape::StoresTheInverse) {
      stored = inv(unknown);
    } else if (shape == Shape::StoresACopy || shape == Shape::StoresACopyKnownAtBoot) {
      stored = var(12);
      pair.addRegister(12, false, BoolExpr::Or(unknown, BoolExpr::And(unknown, var(12))));
      if (shape == Shape::StoresACopyKnownAtBoot) pair.bootsAt(12, true);
    } else if (shape == Shape::LoadsAOne) {
      stored = BoolExpr::Or(unknown, var(34));
    } else if (shape == Shape::LoadsAOneOfTwoInputs) {
      stored = BoolExpr::Or(unknown, BoolExpr::And(var(34), data));
    } else if (shape == Shape::LoadsAZero) {
      stored = BoolExpr::And(unknown, var(34));
    } else if (shape == Shape::LoadsAnInput) {
      stored = mux(var(34), data, unknown);
    }
    pair.addRegister(10, false, mux(select, data, var(18)));
    pair.addRegister(16, false, unknown);
    pair.addRegister(18, false, stored);
    if (shape == Shape::KnownAtBoot) pair.bootsAt(18, true);
    pair.addRegister(20, true, data);
    pair.addOutput(var(10), var(20));
    const auto result = pair.prove();
    EXPECT_THAT(result.provedOutputs, ElementsAre(shape < Shape::KnownAtBoot)) << "shape " << static_cast<int>(shape);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, ARegisterThatOnlyLoadsAOneStandsWithTheConstantAtOne) {
  // A one-entry queue in design 1: a write sets its valid bit and stores a
  // bit that is 1 in every message, in a register without a boot value; a
  // read clears the valid bit. Logic synthesis left that register out of
  // design 2, which reads a 1 in its place. A write needs a gate register
  // that only rare inputs set, so the run from boot never writes and leaves
  // the stored bit unknown. At 0 there, it would stand with the constant
  // until the solver finds a write, and alone after that: in a full queue it
  // could be 0 where design 2 reads a 1, and the data registers would come
  // apart. It keeps a 1 and not a 0, so the reference state gives it 1, and
  // it stands with the constant for good. So it does when it loads a bit
  // that only loads a 1, or keeps its 1 while a register that keeps a 0 is
  // at 0; with the search switched off by its work limit, the output of the
  // first shape stays open.
  //
  // In the last three shapes the bit can be a known 0 in a full queue, a
  // known difference: a clear takes it back to 0, on a plain input or on
  // rare ones that random steps do not show, or it boots at 0 and loads on
  // another condition than the write.
  //   10: valid   12: the stored bit   14: data   16: gate, design 1
  //   18: a bit that the stored bit loads   28: a register that keeps a 0
  //   20: valid   24: data   26: gate, design 2
  //   30, 32, 34: data inputs   36: read   38: clear   50..54: other inputs
  //   60..98: the rare inputs that set the gate
  enum class Shape { LoadsAOne, LoadsABitThatLoadsAOne, BehindAZero, NoSearch, CanFall, CanFallRarely, KnownAtBoot };
  for (const Shape shape : {Shape::LoadsAOne, Shape::LoadsABitThatLoadsAOne, Shape::BehindAZero, Shape::NoSearch,
                            Shape::CanFall, Shape::CanFallRarely, Shape::KnownAtBoot}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* read = var(36);
    BoolExpr* stored = var(12);
    BoolExpr* write = BoolExpr::And(var(16), var(50));
    BoolExpr* other = BoolExpr::And(var(16), var(52));
    pair.addRegister(16, false, BoolExpr::Or(var(16), rareInputs(60, false)));
    pair.bootsAt(16, false);
    pair.addRegister(10, false, BoolExpr::And(inv(read), BoolExpr::Or(write, var(10))));
    pair.bootsAt(10, false);
    if (shape == Shape::LoadsABitThatLoadsAOne) {
      pair.addRegister(18, false, BoolExpr::Or(write, var(18)));
      pair.addRegister(12, false, mux(other, var(18), stored));
    } else if (shape == Shape::BehindAZero) {
      pair.addRegister(28, false, BoolExpr::And(var(28), var(54)));
      pair.addRegister(12, false, BoolExpr::And(inv(var(28)), BoolExpr::Or(write, stored)));
    } else if (shape == Shape::CanFall) {
      pair.addRegister(12, false, BoolExpr::And(inv(var(38)), BoolExpr::Or(write, stored)));
    } else if (shape == Shape::CanFallRarely) {
      BoolExpr* clear = BoolExpr::And(var(38), rareInputs(60, false));
      pair.addRegister(12, false, BoolExpr::And(inv(clear), BoolExpr::Or(write, stored)));
    } else if (shape == Shape::KnownAtBoot) {
      pair.addRegister(12, false, BoolExpr::Or(other, stored));
      pair.bootsAt(12, false);
    } else {
      pair.addRegister(12, false, BoolExpr::Or(write, stored));
    }
    pair.addRegister(14, false, mux(var(10), mux(stored, var(30), var(32)), var(34)));
    pair.addRegister(26, true, BoolExpr::Or(rareInputs(60, true), var(26)));
    pair.bootsAt(26, false);
    pair.addRegister(20, true, BoolExpr::And(inv(read), BoolExpr::Or(BoolExpr::And(var(50), var(26)), var(20))));
    pair.bootsAt(20, false);
    pair.addRegister(24, true, mux(var(20), var(30), var(34)));
    pair.addOutput(var(14), var(24));
    StateSignalLimits limits;
    if (shape == Shape::NoSearch) limits.heldWork = 0;
    const auto result = pair.prove(Config::SolverType::KISSAT, limits);
    EXPECT_THAT(result.provedOutputs, ElementsAre(shape < Shape::NoSearch)) << "shape " << static_cast<int>(shape);
    const size_t found = shape == Shape::LoadsABitThatLoadsAOne ? 2 : shape < Shape::NoSearch ? 1 : 0;
    EXPECT_EQ(result.heldOneBits, found) << "shape " << static_cast<int>(shape);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, TheTwoOutputsOfAFlopHaveOneValueWhereRegistersThatKeepAOneAreLookedFor) {
  // The one-entry queue of the test above in both designs, the stored bit a
  // register without a boot value in each. Design 1 stores a 1. Design 2 is a
  // netlist with a flop that has two outputs: its inverted output is a
  // register of its own, read through an inverter, so the two registers hold
  // the same value.
  //
  // In the first shape the 1 that design 2 stores is the OR of the two
  // outputs, a 1 for any flop. As two free registers the outputs are apart
  // in some state, the stored bit falls from 1 there, and it starts at 0
  // where the one of design 1, which keeps a 1, starts at 1: the data
  // registers come apart. That is the last shape, where the two are not named
  // as one flop. In the second shape the stored bit is the flop, and the
  // data register reads its inverted output: both outputs keep a 1, and
  // both start at 1. A pair that names a register of another pair, or one
  // that the outputs do not read, is passed over: the register named as a
  // third output stays one of its own, and keeps a 1 as it loads one.
  //   10: valid   12: the stored bit   14: data   16: gate, design 1
  //   20: valid   22: the stored bit   24: data   26: gate, design 2
  //   40, 42: the outputs of the flop   44: the inverted output of the stored bit
  //   46: a register named as a third output of the stored bit
  //   30, 32, 34: data inputs   36: read   50: write   56: what the flop loads
  //   60..98: the rare inputs that set the gate
  enum class Shape { StoresTheOrOfTheOutputs, IsTheFlop, TwoRegisters };
  for (const Shape shape : {Shape::StoresTheOrOfTheOutputs, Shape::IsTheFlop, Shape::TwoRegisters}) {
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    BoolExpr* read = var(36);
    BoolExpr* write = BoolExpr::And(var(16), var(50));
    pair.addRegister(16, false, BoolExpr::Or(var(16), rareInputs(60, false)));
    pair.bootsAt(16, false);
    pair.addRegister(10, false, BoolExpr::And(inv(read), BoolExpr::Or(write, var(10))));
    pair.bootsAt(10, false);
    pair.addRegister(12, false, BoolExpr::Or(write, var(12)));
    pair.addRegister(14, false, mux(var(10), mux(var(12), var(30), var(32)), var(34)));
    BoolExpr* write2 = BoolExpr::And(var(50), var(26));
    pair.addRegister(26, true, BoolExpr::Or(rareInputs(60, true), var(26)));
    pair.bootsAt(26, false);
    pair.addRegister(20, true, BoolExpr::And(inv(read), BoolExpr::Or(write2, var(20))));
    pair.bootsAt(20, false);
    if (shape == Shape::IsTheFlop) {
      pair.addRegister(22, true, BoolExpr::Or(write2, var(22)));
      pair.addRegister(44, true, BoolExpr::Or(write2, var(22)));
      pair.addRegister(46, true, BoolExpr::Or(write2, var(22)));
      pair.input.flopOutputs = {{22, 44}, {22, 46}, {40, 42}};
    } else {
      pair.addRegister(40, true, var(56));
      pair.addRegister(42, true, var(56));
      pair.addRegister(22, true, mux(write2, BoolExpr::Or(var(40), inv(var(42))), var(22)));
      if (shape == Shape::StoresTheOrOfTheOutputs) pair.input.flopOutputs = {{40, 42}};
    }
    BoolExpr* stored2 = shape == Shape::IsTheFlop ? BoolExpr::And(var(44), var(46)) : var(22);
    pair.addRegister(24, true, mux(var(20), mux(stored2, var(30), var(32)), var(34)));
    pair.addOutput(var(14), var(24));
    const auto result = pair.prove();
    EXPECT_THAT(result.provedOutputs, ElementsAre(shape != Shape::TwoRegisters)) << "shape " << static_cast<int>(shape);
    const size_t found = shape == Shape::IsTheFlop ? 4 : shape == Shape::TwoRegisters ? 1 : 2;
    EXPECT_EQ(result.heldOneBits, found) << "shape " << static_cast<int>(shape);
    BoolExprCache::destroy();
  }
}

TEST_F(StateSignalCorrespondenceTests, ARegisterThatKeepsEitherValueStartsAtZeroInAnyShape) {
  // A register per design that keeps its value, with no boot value. Design 1
  // writes it as a product of two sums: with the register at 0 and the input
  // unknown, three values give an unknown next value, where it is a 0 for
  // either input value. Such a register keeps a 0 as well as a 1, and starts
  // at 0 like the plain one of design 2.
  //   10: design 1   20: design 2   30: an input
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  pair.addRegister(10, false, BoolExpr::And(BoolExpr::Or(var(30), var(10)), BoolExpr::Or(inv(var(30)), var(10))));
  pair.addRegister(20, true, var(20));
  pair.addOutput(var(10), var(20));
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true));
  EXPECT_EQ(result.chosenStartBits, 2u);
  EXPECT_EQ(result.heldOneBits, 0u);
}

TEST_F(StateSignalCorrespondenceTests, RandomMachinesWithUnknownLegsShowNoKnownDifference) {
  // Small random pairs of machines in which design 1 has multiplexers with a
  // leg that is unknown for good, and design 2 the other leg in their place.
  // What the step proves is checked in three values over every state that
  // can be reached: a register without a boot value starts unknown, and no
  // proved output may be a known 0 in one design against a known 1 in the
  // other. In some runs the leg has a boot value or loads an input, and is
  // then no unknown value. A leg is the unknown value or a register that
  // stores it, and may stand behind its own select; in some runs that
  // register has a boot value or may load a 1.
  //   10, 12, 14: design 1   16: its unknown value   18: a register that
  //   stores it   20, 22, 24: design 2   30, 32: the inputs
  std::mt19937 random(7);
  const auto pick = [&random](size_t count) { return random() % count; };
  const std::vector<size_t> inputs{30, 32};
  size_t proved = 0, open = 0, provedWithALeg = 0, provedWithAStoredLeg = 0;
  for (size_t run = 0; run < 600; ++run) {
    const size_t bits = 1 + pick(3);
    std::array<std::vector<size_t>, 2> registers;
    for (size_t b = 0; b < bits; ++b) {
      registers[0].push_back(10 + 2 * b);
      registers[1].push_back(20 + 2 * b);
    }
    BoolExpr* unknown = var(16);
    size_t legs = 0, storedLegs = 0;
    const auto leg = [&]() {
      ++legs;
      if (pick(2) == 0) return unknown;
      ++storedLegs;
      return var(18);
    };
    // A random function in both designs: over the registers of design 1, and
    // the same over those of design 2 with the other leg for a multiplexer.
    using Both = std::pair<BoolExpr*, BoolExpr*>;
    const std::function<Both(size_t)> function = [&](size_t depth) -> Both {
      if (depth == 0 || pick(4) == 0) {
        const size_t leaf = pick(bits + inputs.size());
        return leaf < bits ? Both{var(registers[0][leaf]), var(registers[1][leaf])}
                           : Both{var(inputs[leaf - bits]), var(inputs[leaf - bits])};
      }
      const Both left = function(depth - 1);
      const Both right = function(depth - 1);
      switch (pick(8)) {
        case 0: return {inv(left.first), inv(left.second)};
        case 1: return {BoolExpr::And(left.first, right.first), BoolExpr::And(left.second, right.second)};
        case 2: return {BoolExpr::Or(left.first, right.first), BoolExpr::Or(left.second, right.second)};
        case 3: return {BoolExpr::Xor(left.first, right.first), BoolExpr::Xor(left.second, right.second)};
        case 4: return {mux(left.first, right.first, leg()), right.second};
        case 5: {
          BoolExpr* value = leg();
          return {BoolExpr::Or(BoolExpr::Or(BoolExpr::And(inv(left.first), value), BoolExpr::And(right.first, value)),
                               BoolExpr::And(left.first, right.first)),
                  right.second};
        }
        case 6: {
          // The leg behind its own select, with the product of the two legs.
          BoolExpr* value = BoolExpr::And(inv(left.first), leg());
          return {BoolExpr::Or(BoolExpr::And(left.first, right.first),
                               BoolExpr::Or(BoolExpr::And(right.first, value), BoolExpr::And(inv(left.first), value))),
                  right.second};
        }
        default:
          // The data behind its own select, in both designs.
          return {mux(inv(left.first), leg(), BoolExpr::And(left.first, right.first)),
                  BoolExpr::And(left.second, right.second)};
      }
    };
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    std::vector<size_t> symbols;
    std::unordered_map<size_t, BoolExpr*> next;
    const size_t changed = pick(4) == 0 ? pick(bits) : bits;
    for (size_t b = 0; b < bits; ++b) {
      const Both both = function(3);
      next.emplace(registers[0][b], both.first);
      next.emplace(registers[1][b], b == changed ? function(3).second : both.second);
    }
    // The leg keeps its value; in some runs it loads an input instead.
    const size_t kind = pick(5);
    next.emplace(16, kind == 4 ? var(inputs[0]) : unknown);
    // The register that stores it: as it is, inverted, or as a flop is
    // written. In some runs it may load a 1 instead, or has a boot value.
    const size_t storing = pick(6);
    next.emplace(18, storing == 1   ? inv(unknown)
                     : storing == 2 ? BoolExpr::Or(BoolExpr::And(var(18), unknown), unknown)
                     : storing == 3 ? BoolExpr::Or(unknown, var(inputs[1]))
                                    : unknown);
    for (size_t side = 0; side < 2; ++side) {
      for (const size_t symbol : registers[side]) {
        symbols.push_back(symbol);
        pair.addRegister(symbol, side != 0, next.at(symbol));
      }
    }
    for (const size_t symbol : {size_t{16}, size_t{18}}) {
      symbols.push_back(symbol);
      pair.addRegister(symbol, false, next.at(symbol));
    }
    std::vector<Both> outputs;
    for (size_t o = 0; o < 2; ++o) {
      const Both both = function(2);
      outputs.emplace_back(both.first, pick(6) == 0 ? function(2).second : both.second);
      pair.addOutput(outputs.back().first, outputs.back().second);
    }
    // Some registers boot at a value, and in some runs the leg does.
    std::unordered_map<size_t, uint8_t> boot;
    for (const size_t symbol : symbols) {
      if (symbol == 16 ? kind == 3 : symbol == 18 ? storing == 4 : pick(5) == 0) {
        boot.emplace(symbol, static_cast<uint8_t>(pick(2)));
        pair.bootsAt(symbol, boot.at(symbol) != 0);
      }
    }
    const auto result = pair.prove();
    std::vector<size_t> claimed;
    for (size_t o = 0; o < result.provedOutputs.size(); ++o) {
      if (result.provedOutputs[o]) claimed.push_back(o);
    }
    (claimed.empty() ? open : proved) += 1;
    provedWithALeg += !claimed.empty() && legs != 0 && kind < 3 ? 1 : 0;
    provedWithAStoredLeg += !claimed.empty() && storedLegs != 0 && kind < 3 && storing != 3 && storing != 4 ? 1 : 0;
    if (!claimed.empty()) {
      // Every state is a number in base 3: one digit per register.
      size_t states = 1;
      for (size_t i = 0; i < symbols.size(); ++i) states *= 3;
      const auto valuesOf = [&](size_t state, size_t input) {
        std::unordered_map<size_t, uint8_t> values;
        for (const size_t symbol : symbols) {
          values.emplace(symbol, static_cast<uint8_t>(state % 3));
          state /= 3;
        }
        for (size_t i = 0; i < inputs.size(); ++i) values.emplace(inputs[i], static_cast<uint8_t>((input >> i) & 1));
        return values;
      };
      size_t start = 0;
      for (size_t i = symbols.size(); i-- > 0;) {
        const auto known = boot.find(symbols[i]);
        start = start * 3 + (known == boot.end() ? 2 : known->second);
      }
      std::vector<char> seen(states, 0);
      std::vector<size_t> stack{start};
      seen[start] = 1;
      bool agree = true;
      while (!stack.empty() && agree) {
        const size_t state = stack.back();
        stack.pop_back();
        for (size_t input = 0; input < 4 && agree; ++input) {
          const auto values = valuesOf(state, input);
          for (const size_t o : claimed) {
            const uint8_t first = knownValueOf(outputs[o].first, values);
            const uint8_t second = knownValueOf(outputs[o].second, values);
            agree = agree && (first == 2 || second == 2 || first == second);
          }
          size_t after = 0;
          for (size_t i = symbols.size(); i-- > 0;) after = after * 3 + knownValueOf(next.at(symbols[i]), values);
          if (seen[after] == 0) {
            seen[after] = 1;
            stack.push_back(after);
          }
        }
      }
      EXPECT_TRUE(agree) << "run " << run << ": a proved output has a known 0 against a known 1";
    }
    BoolExprCache::destroy();
  }
  // Both answers occur often enough for the search to mean something, and so
  // do proofs of machines with such a multiplexer.
  EXPECT_GT(proved, 100u);
  EXPECT_GT(open, 100u);
  EXPECT_GT(provedWithALeg, 50u);
  EXPECT_GT(provedWithAStoredLeg, 25u);
}

TEST_F(StateSignalCorrespondenceTests, LetsACounterBehindEnablesAndAClearCount) {
  // A six-bit counter in each design: it counts while two enables are on and
  // goes to 0 on a clear. A register of each design reads a table of all 64
  // values of the counter. The logic of a value that no state has shown yet
  // stays at 0, so the relation says the counter is never there, and a round
  // finds only the value after the highest one seen. With inputs that mostly
  // keep their value the counter runs on from that state in some patterns,
  // and a few rounds do; with every input at a half it is cleared after a
  // few steps, and there is a round for every few values.
  //   10..20: the counter   22: the register   110..122: design 2
  //   300, 302: the enables   304: the clear   400..526: the table
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* counts = BoolExpr::And(var(300), var(302));
  for (const size_t at : {size_t{0}, size_t{100}}) {
    const bool second = at != 0;
    BoolExpr* carry = counts;
    for (size_t bit = 0; bit < 6; ++bit) {
      BoolExpr* now = var(at + 10 + 2 * bit);
      pair.addRegister(at + 10 + 2 * bit, second,
                       second ? mux(var(304), BoolExpr::createFalse(), BoolExpr::Xor(now, carry))
                              : BoolExpr::And(inv(var(304)), mux(carry, inv(now), now)));
      carry = BoolExpr::And(carry, now);
    }
    BoolExpr* read = BoolExpr::createFalse();
    for (size_t value = 0; value < 64; ++value) {
      // Design 1 compares from the top bit down, design 2 from the low bit up.
      BoolExpr* is = BoolExpr::createTrue();
      for (size_t i = 0; i < 6; ++i) {
        const size_t bit = second ? i : 5 - i;
        BoolExpr* now = var(at + 10 + 2 * bit);
        is = BoolExpr::And(is, ((value >> bit) & 1) != 0 ? now : inv(now));
      }
      read = BoolExpr::Or(read, BoolExpr::And(is, var(400 + 2 * value)));
    }
    pair.addRegister(at + 22, second, read);
  }
  pair.addOutput(var(22), var(122));
  for (size_t bit = 0; bit < 6; ++bit) pair.addOutput(var(10 + 2 * bit), var(110 + 2 * bit));
  const auto result = pair.prove();
  ASSERT_TRUE(result.completed);
  EXPECT_THAT(result.provedOutputs, ::testing::Each(true));
  EXPECT_LE(result.rounds, 12u);
}

TEST_F(StateSignalCorrespondenceTests, AnUndecidedQuestionIsNotAnEqualAnswer) {
  // Each design multiplies two registers of twelve bits row by row over the
  // bits of the second, and keeps the low bit and a middle bit of the
  // product. Design 1 multiplies once more, over the bits of the first, and
  // keeps that middle bit too. It is equal to the other one, but with a
  // handful of conflicts no solver finds that out, and the diagrams of a
  // multiplier grow too large: the output that needs it stays open, the two
  // of the same logic are proved. No step of a question, no window and no
  // round may take "not decided" for "equal". The low bit of the first
  // register is the AND of two inputs in design 1; design 2 keeps the two
  // inputs in registers and takes the AND after them. So the relation ties
  // that bit to logic, and a question that reads it is asked in steps.
  //   10, 12: low and middle bit of design 1   14: its other middle bit
  //   20, 22: low and middle bit of design 2
  //   1000.., 1100..: the two registers of design 1   2000.., 2100..: of
  //   design 2   2090: the second input of the low bit, kept by design 2
  //   300.., 400..: their inputs   298: the second input of the low bit
  constexpr size_t kBits = 12;
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  std::array<std::vector<BoolExpr*>, 2> first, second;
  for (const size_t design : {size_t{0}, size_t{1}}) {
    for (size_t bit = 0; bit < kBits; ++bit) {
      const size_t at = 1000 * (design + 1) + 2 * bit;
      pair.addRegister(at + 100, design != 0, var(400 + 2 * bit));
      second[design].push_back(var(at + 100));
      if (bit != 0) {
        pair.addRegister(at, design != 0, var(300 + 2 * bit));
        first[design].push_back(var(at));
      } else if (design == 0) {
        pair.addRegister(at, false, BoolExpr::And(var(300), var(298)));
        first[design].push_back(var(at));
      } else {
        pair.addRegister(at, true, var(300));
        pair.addRegister(at + 90, true, var(298));
        first[design].push_back(BoolExpr::And(var(at), var(at + 90)));
      }
    }
  }
  const auto rows = productOf(first[0], second[0]);
  const auto columns = productOf(second[0], first[0]);
  const auto other = productOf(first[1], second[1]);
  pair.addRegister(10, false, rows[0]);
  pair.addRegister(12, false, rows[kBits]);
  pair.addRegister(14, false, columns[kBits]);
  pair.addRegister(20, true, other[0]);
  pair.addRegister(22, true, other[kBits]);
  pair.addOutput(var(10), var(20));
  pair.addOutput(var(12), var(22));
  pair.addOutput(var(14), var(22));
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = limits.outputConflicts = 10;
  const auto result = pair.prove(Config::SolverType::KISSAT, limits);
  EXPECT_THAT(result.provedOutputs, ElementsAre(true, true, false));
}

TEST_F(StateSignalCorrespondenceTests, RegistersThatDifferForOneValueOfTheInputsStayOpen) {
  // Each design stores the input `in`. Design 2 stores its complement when
  // forty other inputs are all 1, a value a solver finds at once.
  //   10: design 1   20: design 2   30: in   100..178: the forty inputs
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  BoolExpr* all = BoolExpr::createTrue();
  for (size_t input = 0; input < 40; ++input) all = BoolExpr::And(all, var(100 + 2 * input));
  pair.addRegister(10, false, var(30));
  pair.addRegister(20, true, BoolExpr::Xor(var(30), all));
  pair.addOutput(var(10), var(20));
  const auto result = pair.prove();
  EXPECT_THAT(result.provedOutputs, ElementsAre(false));
}

// The parity of `bits`, one bit after the other.
BoolExpr* parityChain(const std::vector<BoolExpr*>& bits) {
  BoolExpr* parity = bits[0];
  for (size_t bit = 1; bit < bits.size(); ++bit) parity = BoolExpr::Xor(parity, bits[bit]);
  return parity;
}

// The parity of `bits`, in pairs level by level.
BoolExpr* parityTree(std::vector<BoolExpr*> bits) {
  while (bits.size() > 1) {
    std::vector<BoolExpr*> next;
    for (size_t at = 0; at + 1 < bits.size(); at += 2) next.push_back(BoolExpr::Xor(bits[at], bits[at + 1]));
    if (bits.size() % 2 != 0) next.push_back(bits.back());
    bits = std::move(next);
  }
  return bits[0];
}

// Each design keeps the parity of 48 registers that load the inputs: design 1
// adds them one after the other, design 2 in pairs and in another order. With
// `differsInOneState` design 2 inverts its parity in one state of the 48.
//   10: the parity of design 1   20: of design 2
//   1000.., 2000..: the 48 registers of each design   300..: their inputs
Pair parities(bool differsInOneState) {
  constexpr size_t kBits = 48;
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  std::array<std::vector<BoolExpr*>, 2> bits;
  for (const size_t design : {size_t{0}, size_t{1}}) {
    for (size_t bit = 0; bit < kBits; ++bit) {
      const size_t at = 1000 * (design + 1) + 2 * bit;
      pair.addRegister(at, design != 0, var(300 + 2 * bit));
      bits[design].push_back(var(at));
    }
  }
  std::vector<BoolExpr*> scrambled;
  for (size_t i = 0; i < kBits; ++i) scrambled.push_back(bits[1][(i * 29 + 7) % kBits]);
  BoolExpr* tree = parityTree(scrambled);
  if (differsInOneState) {
    BoolExpr* state = BoolExpr::createTrue();
    for (size_t bit = 0; bit < kBits; ++bit) {
      state = BoolExpr::And(state, (bit * 5) % 3 == 0 ? bits[1][bit] : inv(bits[1][bit]));
    }
    tree = BoolExpr::Xor(tree, state);
  }
  pair.addRegister(10, false, parityChain(bits[0]));
  pair.addRegister(20, true, tree);
  pair.addOutput(var(10), var(20));
  return pair;
}

TEST_F(StateSignalCorrespondenceTests, ProvesParityTreesOfTwoShapes) {
  // Two shapes of a parity over 48 bits are equal, and a solver does not find
  // that out in the conflicts a question has: the decision diagrams of the two
  // are the same one. Both solvers get ten conflicts for a whole question, so
  // the answer comes from the diagrams.
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = limits.outputConflicts = 10;
  for (const auto solver : {Config::SolverType::KISSAT, Config::SolverType::CADICAL}) {
    Pair pair = parities(false);
    const auto result = pair.prove(solver, limits);
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(true));
  }
}

TEST_F(StateSignalCorrespondenceTests, ParityTreesThatDifferInOneStateStayOpen) {
  // The same two shapes, with the parity of design 2 inverted in one state of
  // the 48 registers. No simulation run meets that state. The two parities
  // inside are still equal; the two registers that keep them are not.
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = limits.outputConflicts = 10;
  for (const auto solver : {Config::SolverType::KISSAT, Config::SolverType::CADICAL}) {
    Pair pair = parities(true);
    const auto result = pair.prove(solver, limits);
    EXPECT_THAT(result.provedOutputs, ElementsAre(false));
  }
}

// Each design multiplies two registers of `kBits` bits and keeps the middle
// bit of the product: design 1 row by row over the bits of the second
// register, design 2 over the bits of the first. The two are equal.
//   12: the middle bit of design 1   22: of design 2
//   1000.., 1100..: the two registers of design 1   2000.., 2100..: of
//   design 2   300.., 400..: their inputs
Pair products(size_t kBits) {
  Pair pair;
  pair.problem.usesDualRailStateEncoding = true;
  std::array<std::vector<BoolExpr*>, 2> first, second;
  for (const size_t design : {size_t{0}, size_t{1}}) {
    for (size_t bit = 0; bit < kBits; ++bit) {
      const size_t at = 1000 * (design + 1) + 2 * bit;
      pair.addRegister(at, design != 0, var(300 + 2 * bit));
      pair.addRegister(at + 100, design != 0, var(400 + 2 * bit));
      first[design].push_back(var(at));
      second[design].push_back(var(at + 100));
    }
  }
  pair.addRegister(12, false, productOf(first[0], second[0])[kBits]);
  pair.addRegister(22, true, productOf(second[1], first[1])[kBits]);
  pair.addOutput(var(12), var(22));
  return pair;
}

TEST_F(StateSignalCorrespondenceTests, ProvesTwoShapesOfAProductOfSevenBits) {
  // A solver with ten conflicts for a whole question does not find the two
  // shapes equal; their decision diagrams, with the carries read through
  // inverted signals, are the same one.
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = limits.outputConflicts = 10;
  for (const auto solver : {Config::SolverType::KISSAT, Config::SolverType::CADICAL}) {
    Pair pair = products(7);
    const auto result = pair.prove(solver, limits);
    ASSERT_TRUE(result.completed);
    EXPECT_THAT(result.provedOutputs, ElementsAre(true));
  }
}

TEST_F(StateSignalCorrespondenceTests, AProductTooLargeForTheDiagramsStaysOpen) {
  // With nine bits a solver does not find the two shapes equal in the
  // conflicts of a question either, and the diagrams of the multiplier pass
  // their limit of vertices, which is no answer: the output stays open.
  StateSignalLimits limits;
  limits.sweepConflicts = limits.checkConflicts = limits.outputConflicts = 10;
  for (const auto solver : {Config::SolverType::KISSAT, Config::SolverType::CADICAL}) {
    Pair pair = products(9);
    const auto result = pair.prove(solver, limits);
    EXPECT_THAT(result.provedOutputs, ElementsAre(false));
  }
}

TEST(DecisionDiagramsTests, EqualFunctionsAreOneVertexAndAPathToOneSatisfies) {
  // Random functions of six variables, each next to its truth table: bit p of
  // a table is the value where variable v has bit v of p. The diagrams are
  // reduced, so two functions are equal exactly when they are one vertex.
  constexpr uint32_t kVariables = 6;
  using detail::DecisionDiagrams;
  DecisionDiagrams diagrams(size_t{1} << 20);
  std::vector<std::pair<uint32_t, uint64_t>> made{{DecisionDiagrams::kZero, 0},
                                                  {DecisionDiagrams::kOne, ~uint64_t{0}}};
  for (uint32_t variable = 0; variable < kVariables; ++variable) {
    uint64_t table = 0;
    for (uint64_t p = 0; p < 64; ++p) table |= (p >> variable & 1) << p;
    made.emplace_back(diagrams.variable(variable), table);
  }
  std::mt19937 random(7);
  for (size_t run = 0; run < 4000; ++run) {
    const auto [f, tableOfF] = made[random() % made.size()];
    const auto [g, tableOfG] = made[random() % made.size()];
    if (random() % 2 == 0) {
      made.emplace_back(diagrams.conjunction(f, g), tableOfF & tableOfG);
    } else {
      made.emplace_back(diagrams.difference(f, g), tableOfF ^ tableOfG);
    }
  }
  std::map<uint64_t, uint32_t> vertexOf;
  std::map<uint32_t, uint64_t> tableOf;
  size_t functions = 0;
  for (const auto& [vertex, table] : made) {
    ASSERT_NE(vertex, DecisionDiagrams::kNone);
    const auto [byTable, newTable] = vertexOf.emplace(table, vertex);
    EXPECT_EQ(byTable->second, vertex);
    EXPECT_EQ(tableOf.emplace(vertex, table).first->second, table);
    if (!newTable) continue;
    ++functions;
    // The path names variables in rising order; the ones it leaves out are
    // free, and are taken at 0 here.
    uint64_t p = 0;
    uint32_t above = 0;
    for (const auto& [variable, value] : diagrams.satisfy(vertex)) {
      ASSERT_LT(variable, kVariables);
      EXPECT_GE(variable, above);
      above = variable + 1;
      if (value) p |= uint64_t{1} << variable;
    }
    EXPECT_EQ(table >> p & 1, table == 0 ? 0u : 1u);
  }
  EXPECT_EQ(vertexOf.at(0), DecisionDiagrams::kZero);
  EXPECT_EQ(vertexOf.at(~uint64_t{0}), DecisionDiagrams::kOne);
  // The random functions are not a handful of simple ones.
  EXPECT_GT(functions, 1000u);
}

TEST(DecisionDiagramsTests, AnOperationPastTheLimitOfVerticesGivesNone) {
  // The parity of eight variables has two vertices per variable. With room
  // for eight vertices it cannot be built, and nothing built from it can; with
  // room for a hundred it is, and a path to 1 has an odd number of ones.
  using detail::DecisionDiagrams;
  const auto parityOf = [](DecisionDiagrams& diagrams) {
    uint32_t parity = diagrams.variable(0);
    for (uint32_t variable = 1; variable < 8; ++variable) {
      parity = diagrams.difference(parity, diagrams.variable(variable));
    }
    return parity;
  };
  DecisionDiagrams small(8);
  const uint32_t none = parityOf(small);
  EXPECT_EQ(none, DecisionDiagrams::kNone);
  EXPECT_EQ(small.conjunction(none, small.variable(0)), DecisionDiagrams::kNone);
  EXPECT_EQ(small.difference(small.variable(0), none), DecisionDiagrams::kNone);
  // What was built before the limit is still there.
  EXPECT_EQ(small.conjunction(small.variable(0), small.variable(0)), small.variable(0));
  DecisionDiagrams large(100);
  const uint32_t parity = parityOf(large);
  ASSERT_NE(parity, DecisionDiagrams::kNone);
  size_t ones = 0;
  for (const auto& [variable, value] : large.satisfy(parity)) ones += value ? 1 : 0;
  EXPECT_EQ(large.satisfy(parity).size(), 8u);
  EXPECT_EQ(ones % 2, 1u);
}

TEST_F(StateSignalCorrespondenceTests, RandomMachinesAgreeWithAnExhaustiveSearch) {
  // Small random pairs of machines. For what the step proves, an exhaustive
  // search must find a start state that keeps the proved outputs equal on
  // every path, with the boot values that are known in it.
  //   10, 12, 14: design 1   20, 22, 24: design 2   30, 32: the inputs
  std::mt19937 random(1);
  const auto pick = [&random](size_t count) { return random() % count; };
  const std::vector<size_t> inputs{30, 32};
  size_t proved = 0, open = 0;
  for (size_t run = 0; run < 600; ++run) {
    const size_t bits = 1 + pick(3);
    std::array<std::vector<size_t>, 2> registers;
    for (size_t b = 0; b < bits; ++b) {
      registers[0].push_back(10 + 2 * b);
      registers[1].push_back(20 + 2 * b);
    }
    // A random function of the registers of a design and the inputs, over
    // the symbols of design 1.
    const std::function<BoolExpr*(size_t)> function = [&](size_t depth) -> BoolExpr* {
      if (depth == 0 || pick(4) == 0) {
        const size_t leaf = pick(bits + inputs.size());
        return var(leaf < bits ? registers[0][leaf] : inputs[leaf - bits]);
      }
      BoolExpr* left = function(depth - 1);
      BoolExpr* right = function(depth - 1);
      switch (pick(4)) {
        case 0: return inv(left);
        case 1: return BoolExpr::And(left, right);
        case 2: return BoolExpr::Or(left, right);
        default: return BoolExpr::Xor(left, right);
      }
    };
    // The same function over the symbols of design 2.
    const std::function<BoolExpr*(BoolExpr*)> other = [&](BoolExpr* expr) -> BoolExpr* {
      switch (expr->getOp()) {
        case Op::VAR:
          return expr->getId() >= 10 && expr->getId() < 20 ? var(expr->getId() + 10) : expr;
        case Op::NOT: return inv(other(expr->getLeft()));
        case Op::AND: return BoolExpr::And(other(expr->getLeft()), other(expr->getRight()));
        case Op::OR: return BoolExpr::Or(other(expr->getLeft()), other(expr->getRight()));
        default: return BoolExpr::Xor(other(expr->getLeft()), other(expr->getRight()));
      }
    };
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    std::array<std::vector<BoolExpr*>, 2> next;
    // Design 2 is design 1 with some functions of its own, or with a
    // register that keeps the complement.
    const size_t changed = pick(3) == 0 ? pick(bits) : bits;
    const size_t complemented = pick(3) == 0 ? pick(bits) : bits;
    const auto read = [&](BoolExpr* expr) {
      // Every read of the complemented register is inverted.
      const std::function<BoolExpr*(BoolExpr*)> walk = [&](BoolExpr* at) -> BoolExpr* {
        switch (at->getOp()) {
          case Op::VAR:
            return complemented < bits && at->getId() == registers[1][complemented] ? inv(at) : at;
          case Op::NOT: return inv(walk(at->getLeft()));
          case Op::AND: return BoolExpr::And(walk(at->getLeft()), walk(at->getRight()));
          case Op::OR: return BoolExpr::Or(walk(at->getLeft()), walk(at->getRight()));
          default: return BoolExpr::Xor(walk(at->getLeft()), walk(at->getRight()));
        }
      };
      return walk(other(expr));
    };
    for (size_t b = 0; b < bits; ++b) {
      BoolExpr* first = function(3);
      BoolExpr* second = b == changed ? read(function(3)) : read(first);
      next[0].push_back(first);
      next[1].push_back(b == complemented ? inv(second) : second);
      pair.addRegister(registers[0][b], false, next[0][b]);
      pair.addRegister(registers[1][b], true, next[1][b]);
    }
    std::vector<std::pair<BoolExpr*, BoolExpr*>> outputs;
    for (size_t o = 0; o < 2; ++o) {
      BoolExpr* first = function(2);
      outputs.emplace_back(first, pick(6) == 0 ? read(function(2)) : read(first));
      pair.addOutput(outputs.back().first, outputs.back().second);
    }
    // Some registers boot at a value.
    std::unordered_map<size_t, bool> boot;
    for (size_t side = 0; side < 2; ++side) {
      for (const size_t symbol : registers[side]) {
        if (pick(5) == 0) {
          boot.emplace(symbol, pick(2) != 0);
          pair.bootsAt(symbol, boot.at(symbol));
        }
      }
    }
    const auto result = pair.prove();
    std::vector<size_t> claimed;
    for (size_t o = 0; o < result.provedOutputs.size(); ++o) {
      if (result.provedOutputs[o]) claimed.push_back(o);
    }
    (claimed.empty() ? open : proved) += 1;
    if (!claimed.empty()) {
      // Every state is a number: bit b of design d is bit d * bits + b.
      const size_t states = size_t{1} << (2 * bits);
      const auto valuesOf = [&](size_t state, size_t input) {
        std::unordered_map<size_t, bool> values;
        for (size_t side = 0; side < 2; ++side) {
          for (size_t b = 0; b < bits; ++b) {
            values.emplace(registers[side][b], ((state >> (side * bits + b)) & 1) != 0);
          }
        }
        for (size_t i = 0; i < inputs.size(); ++i) values.emplace(inputs[i], ((input >> i) & 1) != 0);
        return values;
      };
      bool found = false;
      for (size_t start = 0; start < states && !found; ++start) {
        const auto startValues = valuesOf(start, 0);
        if (std::any_of(boot.begin(), boot.end(), [&](const auto& entry) {
              return startValues.at(entry.first) != entry.second;
            })) {
          continue;
        }
        std::vector<char> seen(states, 0);
        std::vector<size_t> stack{start};
        seen[start] = 1;
        bool equal = true;
        while (!stack.empty() && equal) {
          const size_t state = stack.back();
          stack.pop_back();
          for (size_t input = 0; input < 4 && equal; ++input) {
            const auto values = valuesOf(state, input);
            for (const size_t o : claimed) {
              equal = equal && valueOf(outputs[o].first, values) == valueOf(outputs[o].second, values);
            }
            size_t after = 0;
            for (size_t side = 0; side < 2; ++side) {
              for (size_t b = 0; b < bits; ++b) {
                after |= size_t{valueOf(next[side][b], values)} << (side * bits + b);
              }
            }
            if (seen[after] == 0) {
              seen[after] = 1;
              stack.push_back(after);
            }
          }
        }
        found = equal;
      }
      EXPECT_TRUE(found) << "run " << run << ": no start state keeps the proved outputs equal";
    }
    BoolExprCache::destroy();
  }
  // Both answers occur often enough for the search to mean something.
  EXPECT_GT(proved, 100u);
  EXPECT_GT(open, 100u);
}

// The value of a function in a state: `values` by symbol, in a vector.
bool valueIn(BoolExpr* expr, const std::vector<char>& values) {
  switch (expr->getOp()) {
    case Op::VAR:
      return expr->getId() < 2 ? expr->getId() == 1 : values[expr->getId()] != 0;
    case Op::NOT:
      return !valueIn(expr->getLeft(), values);
    case Op::AND:
      return valueIn(expr->getLeft(), values) && valueIn(expr->getRight(), values);
    case Op::OR:
      return valueIn(expr->getLeft(), values) || valueIn(expr->getRight(), values);
    default:
      return valueIn(expr->getLeft(), values) != valueIn(expr->getRight(), values);
  }
}

TEST_F(StateSignalCorrespondenceTests, RandomMachinesOfBlocksAgreeWithAnExhaustiveSearch) {
  // Random pairs of machines made of three blocks of two registers. A block
  // reads its own registers, the inputs, and in some runs a register of the
  // block before it: what a round finds in one block then changes the
  // questions of the blocks after it and of no other. Design 2 has some gates
  // in another shape than design 1. In some runs design 1
  // also has a register that keeps the XOR of the two of its first block, for
  // which design 2 has logic only. For what the step proves, an exhaustive
  // search must find a start state that keeps the proved outputs equal on
  // every path, with the boot values that are known in it.
  //   100..110: design 1   180: its XOR register   200..210: design 2
  //   300, 302: the inputs
  constexpr size_t kBlocks = 3;
  constexpr size_t kParity = 180;
  std::mt19937 random(7);
  const auto pick = [&random](size_t count) { return random() % count; };
  const auto symbolOf = [](size_t side, size_t block, size_t bit) {
    return 100 + 100 * side + 2 * (2 * block + bit);
  };
  const std::vector<size_t> inputs{300, 302};
  size_t proved = 0, open = 0;
  for (size_t run = 0; run < 200; ++run) {
    std::array<bool, kBlocks> chained{};
    for (size_t block = 1; block < kBlocks; ++block) chained[block] = pick(2) == 0;
    // A random function of what a block of design 1 may read.
    const std::function<BoolExpr*(size_t, size_t)> function = [&](size_t block, size_t depth) -> BoolExpr* {
      if (depth == 0 || pick(4) == 0) {
        const size_t leaf = pick(2 + inputs.size() + (chained[block] ? 1 : 0));
        if (leaf < 2) return var(symbolOf(0, block, leaf));
        if (leaf < 2 + inputs.size()) return var(inputs[leaf - 2]);
        return var(symbolOf(0, block - 1, pick(2)));
      }
      BoolExpr* left = function(block, depth - 1);
      BoolExpr* right = function(block, depth - 1);
      switch (pick(4)) {
        case 0: return inv(left);
        case 1: return BoolExpr::And(left, right);
        case 2: return BoolExpr::Or(left, right);
        default: return BoolExpr::Xor(left, right);
      }
    };
    // Design 2 is design 1 with, per block, at times a function of its own
    // and at times a register that keeps the complement.
    std::array<size_t, kBlocks> changed{}, complemented{};
    for (size_t block = 0; block < kBlocks; ++block) {
      changed[block] = pick(4) == 0 ? pick(2) : 2;
      complemented[block] = pick(4) == 0 ? pick(2) : 2;
    }
    const auto isComplemented = [&](size_t symbol) {
      for (size_t block = 0; block < kBlocks; ++block) {
        if (complemented[block] < 2 && symbol == symbolOf(1, block, complemented[block])) return true;
      }
      return false;
    };
    // The same function over the registers of design 2, with some of its
    // gates in another shape: equal logic of the two designs is then not the
    // same structure, and the step has to ask for it.
    const std::function<BoolExpr*(BoolExpr*)> read = [&](BoolExpr* expr) -> BoolExpr* {
      if (expr->getOp() == Op::VAR) {
        if (expr->getId() < 100 || expr->getId() >= kParity) return expr;
        BoolExpr* second = var(expr->getId() + 100);
        return isComplemented(expr->getId() + 100) ? inv(second) : second;
      }
      BoolExpr* left = read(expr->getLeft());
      if (expr->getOp() == Op::NOT) return inv(left);
      BoolExpr* right = read(expr->getRight());
      const bool reshaped = pick(2) == 0;
      switch (expr->getOp()) {
        case Op::AND:
          return BoolExpr::And(left, reshaped ? BoolExpr::Or(right, inv(left)) : right);
        case Op::OR:
          return BoolExpr::Or(left, reshaped ? BoolExpr::And(right, inv(left)) : right);
        default:
          return reshaped ? BoolExpr::Or(BoolExpr::And(left, inv(right)), BoolExpr::And(inv(left), right))
                          : BoolExpr::Xor(left, right);
      }
    };
    Pair pair;
    pair.problem.usesDualRailStateEncoding = true;
    // The registers in the order of the bits of a state, and their functions.
    std::vector<size_t> registers;
    std::vector<BoolExpr*> next;
    const auto add = [&](size_t symbol, bool secondDesign, BoolExpr* function) {
      registers.push_back(symbol);
      next.push_back(function);
      pair.addRegister(symbol, secondDesign, function);
    };
    std::array<std::array<BoolExpr*, 2>, kBlocks> first{};
    for (size_t block = 0; block < kBlocks; ++block) {
      for (size_t bit = 0; bit < 2; ++bit) {
        first[block][bit] = function(block, 3);
        add(symbolOf(0, block, bit), false, first[block][bit]);
      }
    }
    for (size_t block = 0; block < kBlocks; ++block) {
      for (size_t bit = 0; bit < 2; ++bit) {
        BoolExpr* second = bit == changed[block] ? read(function(block, 3)) : read(first[block][bit]);
        add(symbolOf(1, block, bit), true, bit == complemented[block] ? inv(second) : second);
      }
    }
    const bool parity = pick(3) == 0;
    if (parity) add(kParity, false, BoolExpr::Xor(first[0][0], first[0][1]));
    std::vector<std::pair<BoolExpr*, BoolExpr*>> outputs;
    for (size_t block = 0; block < kBlocks; ++block) {
      BoolExpr* own = function(block, 2);
      BoolExpr* both = BoolExpr::Xor(var(symbolOf(0, 0, 0)), var(symbolOf(0, 0, 1)));
      const bool usesParity = parity && block == 0;
      BoolExpr* one = usesParity ? BoolExpr::Xor(var(kParity), own) : own;
      BoolExpr* two = pick(6) == 0 ? read(function(block, 2)) : read(usesParity ? BoolExpr::Xor(both, own) : own);
      outputs.emplace_back(one, two);
      pair.addOutput(one, two);
    }
    // Some registers boot at a value.
    std::vector<std::pair<size_t, bool>> boot;
    for (size_t bit = 0; bit < registers.size(); ++bit) {
      if (pick(6) != 0) continue;
      boot.emplace_back(bit, pick(2) != 0);
      pair.bootsAt(registers[bit], boot.back().second);
    }
    const auto result = pair.prove();
    std::vector<size_t> claimed;
    for (size_t o = 0; o < result.provedOutputs.size(); ++o) {
      if (result.provedOutputs[o]) claimed.push_back(o);
    }
    proved += claimed.empty() ? 0 : 1;
    open += claimed.size() < outputs.size() ? 1 : 0;
    if (!claimed.empty()) {
      // A state is lost when a proved output differs in it, or when an input
      // leads from it to a lost state.
      const size_t states = size_t{1} << registers.size();
      std::vector<char> lost(states, 0), values(304, 0);
      std::vector<std::vector<uint32_t>> before(states);
      std::vector<uint32_t> stack;
      for (size_t state = 0; state < states; ++state) {
        for (size_t bit = 0; bit < registers.size(); ++bit) values[registers[bit]] = (state >> bit) & 1;
        for (size_t input = 0; input < 4; ++input) {
          for (size_t i = 0; i < inputs.size(); ++i) values[inputs[i]] = (input >> i) & 1;
          for (const size_t o : claimed) {
            if (valueIn(outputs[o].first, values) != valueIn(outputs[o].second, values)) lost[state] = 1;
          }
          size_t after = 0;
          for (size_t bit = 0; bit < registers.size(); ++bit) {
            after |= size_t{valueIn(next[bit], values)} << bit;
          }
          before[after].push_back(static_cast<uint32_t>(state));
        }
        if (lost[state] != 0) stack.push_back(static_cast<uint32_t>(state));
      }
      while (!stack.empty()) {
        const uint32_t state = stack.back();
        stack.pop_back();
        for (const uint32_t from : before[state]) {
          if (std::exchange(lost[from], 1) == 0) stack.push_back(from);
        }
      }
      bool found = false;
      for (size_t start = 0; start < states && !found; ++start) {
        found = lost[start] == 0 && std::all_of(boot.begin(), boot.end(), [&](const auto& entry) {
          return (((start >> entry.first) & 1) != 0) == entry.second;
        });
      }
      EXPECT_TRUE(found) << "run " << run << ": no start state keeps the proved outputs equal";
    }
    BoolExprCache::destroy();
  }
  // Runs with a proved output and runs with an open one both occur often
  // enough for the search to mean something.
  EXPECT_GT(proved, 100u);
  EXPECT_GT(open, 40u);
}

}  // namespace
}  // namespace KEPLER_FORMAL::SEC
