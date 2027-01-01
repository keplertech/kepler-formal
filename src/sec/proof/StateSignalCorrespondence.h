// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "../../config/Config.h"
#include "BoolExpr.h"
#include "kinduction/KInductionProblem.h"

namespace KEPLER_FORMAL::SEC {

// The two designs in 0/1: every register is one symbol.
struct StateSignalInput {
  // Per register its symbol and its next value, in symbol order.
  std::vector<std::pair<size_t, BoolExpr*>> transitions;
  // Per compared output the function of each design; null where an output has
  // none.
  std::vector<std::pair<BoolExpr*, BoolExpr*>> outputs;
  // The bits of every register of several bits, each a register of one design
  // by its name. They are looked at for codes they never hold.
  std::vector<std::vector<size_t>> namedRegisters;
  // The two outputs of every flop that has both, each a register here by its
  // symbol. Read as they are here, the two hold the same value.
  std::vector<std::pair<size_t, size_t>> flopOutputs;
};

// Engineering limits, all counted work.
struct StateSignalLimits {
  size_t nodes = size_t{1} << 25;
  size_t rounds = 256;
  // Of the gates in the class of a register, the first ones in circuit order
  // take part in the relation.
  size_t gatesPerClass = 4;
  // A gate that reads registers only, and at most this many, takes part in
  // the relation while it is in the class of a register or of the constant.
  size_t relationSupport = 6;
  // A register of at most this many bits is looked at for unused codes, and
  // has them when it holds at most this many.
  size_t codeBits = 64;
  size_t heldCodes = 64;
  // The search for unused codes ends after this many solver variables, summed
  // over its queries.
  uint64_t codeWork = uint64_t{1} << 31;
  // The search for registers that keep a 1 ends after this many solver
  // variables, summed over its queries.
  uint64_t heldWork = uint64_t{1} << 34;
  // Simulation: input weight sets, and frames of each.
  size_t weightSets = 64;
  size_t weightSetFrames = 128;
  // Conflicts a question may take: in the pass over all signals of a round,
  // for the ones that pass left undecided, and for an output at the end.
  int64_t sweepConflicts = 2000;
  int64_t checkConflicts = 100000;
  int64_t outputConflicts = 200000;
};

struct StateSignalResult {
  // Whether a relation was found that holds in a start state and in every
  // state reached from it.
  bool completed = false;
  std::vector<bool> provedOutputs;
  size_t registers = 0;
  size_t rounds = 0;
  // The rounds among them that asked a relation again in full, because the
  // round before had found it with answers of an earlier one.
  size_t fullRounds = 0;
  // Registers unknown at boot that the start state of the proof gives a
  // value: the relation holds from one such state.
  size_t chosenStartBits = 0;
  // Registers unknown at boot that keep a 1 and not a 0: the state the search
  // starts from gives them 1.
  size_t heldOneBits = 0;
};

// Proves outputs of the two designs equal by a relation between their
// registers and signals, found and proved on the 0/1 functions. The problem
// is not changed. A proved output never has a known 0 in one design where the
// other has a known 1: a value known from the boot state is the value from
// every state that fills its unknown registers in (Bryant and Seger, "Formal
// verification of digital circuits using symbolic ternary system models",
// CAV 1990, section 1: the monotonicity of a ternary model), and the proof
// holds from one of those states. An output that is unknown in one design and
// known in the other is not told apart.
StateSignalResult proveStateSignalCorrespondence(
    const KInductionProblem& problem,
    const StateSignalInput& input,
    Config::SolverType solverType,
    const StateSignalLimits& limits = {});

namespace detail {

// Decision diagrams with one vertex per function under a fixed order of the
// variables (Bryant, "Graph-based algorithms for Boolean function
// manipulation", IEEE Trans. Computers 35(8), 1986: Apply with its table of
// the pairs done, section 4.3, and Satisfy-one, section 4.6). A vertex is
// looked up before it is made, so the diagrams stay reduced (Brace, Rudell
// and Bryant, "Efficient implementation of a BDD package", DAC 1990, section
// 4.3). Vertex 0 is the constant 0 and vertex 1 the constant 1.
class DecisionDiagrams {
 public:
  static constexpr uint32_t kZero = 0;
  static constexpr uint32_t kOne = 1;
  // What an operation gives once there are more vertices than allowed.
  static constexpr uint32_t kNone = ~uint32_t{0};

  explicit DecisionDiagrams(size_t vertexLimit)
      : limit_(vertexLimit), vertices_{{kNone, kZero, kZero}, {kNone, kOne, kOne}} {}

  uint32_t variable(uint32_t level) { return vertex(level, kZero, kOne); }
  uint32_t conjunction(uint32_t f, uint32_t g) { return apply(false, f, g); }
  uint32_t difference(uint32_t f, uint32_t g) { return apply(true, f, g); }

  // Values of the variables on one path to the constant 1.
  std::vector<std::pair<uint32_t, bool>> satisfy(uint32_t f) const {
    std::vector<std::pair<uint32_t, bool>> values;
    while (f > kOne) {
      const Vertex& at = vertices_[f];
      const bool value = at.high != kZero;
      values.emplace_back(at.level, value);
      f = value ? at.high : at.low;
    }
    return values;
  }

 private:
  struct Vertex {
    uint32_t level;
    uint32_t low, high;
  };
  struct Hash {
    size_t operator()(const std::array<uint32_t, 3>& key) const {
      uint64_t mixed = (uint64_t{key[1]} << 32 | key[2]) * 0x9E3779B97F4A7C15ULL + key[0];
      mixed = (mixed ^ (mixed >> 29)) * 0xBF58476D1CE4E5B9ULL;
      return static_cast<size_t>(mixed ^ (mixed >> 32));
    }
  };

  uint32_t vertex(uint32_t level, uint32_t low, uint32_t high) {
    if (low == high) return low;
    const auto [it, added] = unique_.try_emplace({level, low, high}, static_cast<uint32_t>(vertices_.size()));
    if (added) vertices_.push_back({level, low, high});
    return it->second;
  }

  uint32_t apply(bool difference, uint32_t f, uint32_t g) {
    if (f == kNone || g == kNone) return kNone;
    if (f == g) return difference ? kZero : f;
    if (f > g) std::swap(f, g);
    if (f == kZero) return difference ? g : kZero;
    if (f == kOne && !difference) return g;
    const std::array<uint32_t, 3> key{difference ? 1u : 0u, f, g};
    if (const auto known = done_.find(key); known != done_.end()) return known->second;
    if (vertices_.size() >= limit_ || done_.size() >= 4 * limit_) return kNone;
    const Vertex a = vertices_[f], b = vertices_[g];
    const uint32_t level = std::min(a.level, b.level);
    std::array<uint32_t, 2> halves;
    for (const bool high : {false, true}) {
      const uint32_t x = a.level != level ? f : high ? a.high : a.low;
      const uint32_t y = b.level != level ? g : high ? b.high : b.low;
      halves[high] = apply(difference, x, y);
      if (halves[high] == kNone) return kNone;
    }
    const uint32_t result = vertex(level, halves[0], halves[1]);
    done_.emplace(key, result);
    return result;
  }

  const size_t limit_;
  std::vector<Vertex> vertices_;
  std::unordered_map<std::array<uint32_t, 3>, uint32_t, Hash> unique_;
  std::unordered_map<std::array<uint32_t, 3>, uint32_t, Hash> done_;
};

}  // namespace detail

}  // namespace KEPLER_FORMAL::SEC
