// Copyright 2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "proof/StateSignalCorrespondence.h"

#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "sat/SATSolverWrapper.h"

namespace KEPLER_FORMAL::SEC {

namespace {

constexpr uint32_t kNone = ~uint32_t{0};
constexpr uint64_t kAllPatterns = ~uint64_t{0};
constexpr uint8_t kUnknown = 2;
constexpr int64_t kNoTickLimit = -1;

// A node of a logic graph, read plainly or inverted.
using Edge = uint32_t;
constexpr Edge kFalse = 0;
constexpr Edge kTrue = 1;
constexpr Edge edgeOf(uint32_t node) { return node << 1; }
constexpr uint32_t nodeOf(Edge edge) { return edge >> 1; }
constexpr bool isInverted(Edge edge) { return (edge & 1u) != 0; }
constexpr Edge invertIf(Edge edge, bool invert) { return edge ^ (invert ? 1u : 0u); }

// Logic of two-input conjunctions and exclusive ors with one node per
// function of two edges (Kuehlmann, Paruthi, Krohm and Ganai, "Robust Boolean
// reasoning for equivalence checking and functional property verification",
// IEEE TCAD 21(12), 2002; with a second operator next to the conjunction:
// Abdulla, Bjesse and Een, "Symbolic reachability analysis based on SAT
// solvers", TACAS 2000, section 4, where conjunctions and equivalences have
// one vertex per operator and operands, and the inverters are on the edges).
// Operands have lower numbers than the gates that read them; node 0 is the
// constant 0.
class LogicGraph {
 public:
  LogicGraph() : gates_(1), table_(size_t{1} << 12, kNone) {}

  uint32_t addLeaf() {
    gates_.push_back({});
    return static_cast<uint32_t>(gates_.size() - 1);
  }

  Edge conjunction(Edge a, Edge b) {
    if (a == b) return a;
    if ((a ^ b) == 1u || a == kFalse || b == kFalse) return kFalse;
    if (a == kTrue) return b;
    if (b == kTrue) return a;
    return edgeOf(gate(std::min(a, b), std::max(a, b)));
  }

  // An exclusive or keeps the inverters of its operands as the source has
  // them.
  Edge difference(Edge a, Edge b) {
    if (a == b) return kFalse;
    if ((a ^ b) == 1u) return kTrue;
    if (nodeOf(a) == 0) return invertIf(b, isInverted(a));
    if (nodeOf(b) == 0) return invertIf(a, isInverted(b));
    return edgeOf(gate(std::max(a, b), std::min(a, b)));
  }

  // The gate of `node`, read in another graph, over the edges `a` and `b`.
  Edge same(const LogicGraph& from, uint32_t node, Edge a, Edge b) {
    return from.isDifference(node) ? difference(a, b) : conjunction(a, b);
  }

  size_t size() const { return gates_.size(); }
  bool isGate(uint32_t node) const { return gates_[node].left != kNone; }
  // The order of the operands tells the two kinds of gates apart.
  bool isDifference(uint32_t node) const { return gates_[node].left > gates_[node].right; }
  Edge left(uint32_t node) const { return gates_[node].left; }
  Edge right(uint32_t node) const { return gates_[node].right; }

 private:
  struct Gate {
    Edge left = kNone;
    Edge right = kNone;
  };

  static size_t hash(Edge left, Edge right) {
    uint64_t key = (uint64_t{left} << 32) | right;
    key *= 0x9E3779B97F4A7C15ULL;
    return static_cast<size_t>(key ^ (key >> 29));
  }

  uint32_t gate(Edge left, Edge right) {
    if (gates_.size() * 2 > table_.size()) {
      table_.assign(table_.size() * 4, kNone);
      for (uint32_t node = 1; node < gates_.size(); ++node) {
        if (isGate(node)) table_[slotOf(gates_[node].left, gates_[node].right)] = node;
      }
    }
    uint32_t& entry = table_[slotOf(left, right)];
    if (entry == kNone) {
      entry = static_cast<uint32_t>(gates_.size());
      gates_.push_back({left, right});
    }
    return entry;
  }

  size_t slotOf(Edge left, Edge right) const {
    size_t slot = hash(left, right) & (table_.size() - 1);
    while (table_[slot] != kNone &&
           (gates_[table_[slot]].left != left || gates_[table_[slot]].right != right)) {
      slot = (slot + 1) & (table_.size() - 1);
    }
    return slot;
  }

  std::vector<Gate> gates_;
  std::vector<uint32_t> table_;
};

using detail::DecisionDiagrams;

struct Register {
  size_t symbol = 0;
  Edge next = kFalse;
  uint8_t start = kUnknown;
  bool second = false;
};

// The bits of a register that leaves codes unused, and the codes it holds.
struct CodedRegister {
  std::vector<uint32_t> registers;
  std::vector<std::vector<uint8_t>> held;
};

// Both designs side by side with common inputs. Node 0 is the constant, then
// come the registers in order, then the inputs, then the gates.
struct Machine {
  LogicGraph logic;
  std::vector<Register> registers;
  size_t inputs = 0;
  uint32_t firstGate = 1;
  std::vector<std::vector<std::pair<Edge, Edge>>> outputs;
  std::vector<CodedRegister> coded;
  // Per register, whether it keeps a 1 and not a 0 (findHeldOnes).
  std::vector<uint8_t> heldOnes;
  // Per register, the register that is the other output of its flop; itself
  // where the flop has one output.
  std::vector<uint32_t> otherOutput;
  // Per node, whether it reads registers only, and the designs of these: 1
  // for the first, 2 for the second, 3 for both.
  std::vector<uint8_t> stateOnly;
  std::vector<uint8_t> designs;
  // Per node, whether it is data read from a memory, which no class takes
  // (KInductionProblem::memoryReadData).
  std::vector<uint8_t> readData;

  uint32_t firstInput() const { return static_cast<uint32_t>(1 + registers.size()); }
  bool isRegister(uint32_t node) const { return node != 0 && node < firstInput(); }
};

// Reads the logic the open outputs depend on, through any number of cycles
// (Biere, Clarke, Raimi and Zhu, "Verifying safety properties of a PowerPC
// microprocessor using symbolic model checking without BDDs", CAV 1999,
// section 4: a state variable outside the cone of influence of a property
// does not affect it and can be removed).
bool buildMachine(const KInductionProblem& problem, const StateSignalInput& input,
                  size_t nodeLimit, Machine& machine) {
  std::unordered_map<size_t, BoolExpr*> transitionOf;
  for (const auto& [symbol, next] : input.transitions) {
    if (next != nullptr) transitionOf.emplace(symbol, next);
  }
  std::unordered_set<const BoolExpr*> seen;
  std::set<size_t> registers, inputs;
  std::vector<BoolExpr*> stack;
  const auto open = [&](size_t i) {
    return !(i < problem.structurallyProvedOutputs.size() && problem.structurallyProvedOutputs[i]) &&
           input.outputs[i].first != nullptr && input.outputs[i].second != nullptr;
  };
  const auto visit = [&](BoolExpr* expr) {
    if (expr != nullptr && seen.insert(expr).second) stack.push_back(expr);
  };
  for (size_t i = 0; i < input.outputs.size(); ++i) {
    if (open(i)) {
      visit(input.outputs[i].first);
      visit(input.outputs[i].second);
    }
  }
  while (!stack.empty()) {
    BoolExpr* expr = stack.back();
    stack.pop_back();
    if (expr->getOp() == Op::VAR) {
      const size_t symbol = expr->getId();
      if (symbol < 2) continue;
      const auto it = transitionOf.find(symbol);
      if (it == transitionOf.end()) {
        inputs.insert(symbol);
      } else if (registers.insert(symbol).second) {
        visit(it->second);
      }
      continue;
    }
    visit(expr->getLeft());
    if (expr->getOp() != Op::NOT) visit(expr->getRight());
  }
  seen.clear();
  const std::unordered_set<size_t> second(problem.state1Symbols.begin(), problem.state1Symbols.end());
  // A register is known at boot when its rails hold a binary value there.
  std::unordered_map<size_t, bool> assigned;
  for (const auto& [symbol, value] : problem.initialStateAssignments) assigned[symbol] = value;
  std::unordered_set<size_t> knownAtBoot;
  for (const auto& rails : problem.dualRailStatePairs) {
    const auto one = assigned.find(rails.mayBeOne);
    const auto zero = assigned.find(rails.mayBeZero);
    if (one == assigned.end() || zero == assigned.end() || one->second == zero->second) continue;
    knownAtBoot.insert(rails.mayBeOne);
    knownAtBoot.insert(rails.mayBeZero);
  }
  std::unordered_map<size_t, Edge> leafOf;
  // The registers that are unknown for good: a register without a start
  // value whose next value is its own, and a register without a start value
  // that only stores the value of such a register, or its inverse. A
  // high-impedance value that logic reads, an X literal and a net without a
  // driver are registers of the first kind (Nopper and Scholl, "Symbolic
  // model checking for incomplete designs with flexible modeling of
  // unknowns", IEEE Transactions on Computers 62(6), 2013, definition 9: the
  // output of a missing part is the unknown value in every state and under
  // every input; theorem 4: a value that is known all the same holds for any
  // sequential design in the place of that part). In the three-valued run a
  // register of the second kind is unknown at boot and, its next value being
  // unknown in every cycle, in every cycle after: the inverse of an unknown
  // value is unknown, and so is the OR of an unknown value with its product
  // with any value, which is how the next value of a flop is written
  // (Bryant and Seger, "Formal verification of digital circuits using
  // symbolic ternary system models", CAV 1990, sections 1.1 and 2, for the
  // operators on three values).
  std::unordered_set<size_t> forGood;
  // What a register stores: its next value without inverters and without
  // the product with its own value.
  const auto stored = [&](size_t symbol) {
    const auto own = [&](const BoolExpr* expr) { return expr->getOp() == Op::VAR && expr->getId() == symbol; };
    const auto holds = [&](const BoolExpr* product, const BoolExpr* value) {
      return product->getOp() == Op::AND && ((product->getLeft() == value && own(product->getRight())) ||
                                             (product->getRight() == value && own(product->getLeft())));
    };
    const BoolExpr* next = transitionOf.at(symbol);
    for (;;) {
      if (next->getOp() == Op::NOT) {
        next = next->getLeft();
      } else if (next->getOp() == Op::OR && holds(next->getRight(), next->getLeft())) {
        next = next->getLeft();
      } else if (next->getOp() == Op::OR && holds(next->getLeft(), next->getRight())) {
        next = next->getRight();
      } else {
        return next;
      }
    }
  };
  for (bool grown = true; grown;) {
    grown = false;
    for (const size_t symbol : registers) {
      if (knownAtBoot.contains(symbol) || forGood.contains(symbol)) continue;
      const BoolExpr* next = transitionOf.at(symbol);
      bool unknown = next->getOp() == Op::VAR && next->getId() == symbol;
      if (!unknown) {
        next = stored(symbol);
        unknown = next->getOp() == Op::VAR && forGood.contains(next->getId());
      }
      if (!unknown) continue;
      forGood.insert(symbol);
      grown = true;
    }
  }
  // Per leaf, whether it is unknown for good.
  std::vector<uint8_t> unknownForGood(1, 0);
  for (const bool design : {false, true}) {
    for (const size_t symbol : registers) {
      if (second.contains(symbol) != design) continue;
      leafOf.emplace(symbol, edgeOf(machine.logic.addLeaf()));
      machine.registers.push_back({symbol, kFalse, kUnknown, design});
      unknownForGood.push_back(forGood.contains(symbol));
    }
  }
  for (const size_t symbol : inputs) {
    leafOf.emplace(symbol, edgeOf(machine.logic.addLeaf()));
  }
  machine.inputs = inputs.size();
  machine.firstGate = static_cast<uint32_t>(machine.logic.size());
  std::unordered_map<const BoolExpr*, Edge> edges;
  bool readable = true;
  // The OR of `a` and `b`, where it is a multiplexer one data leg of which
  // is unknown for good: the other data leg. kNone otherwise. The OR is one
  // of products: select and leg, the complement of the select and the unknown
  // leg, and any number of products that hold the leg, as the product of the
  // two legs that a multiplexer is written with. The unknown leg may stand
  // behind the complement of the select once more, as in a multiplexer that
  // ends in a constant: its product is read with the operands of the
  // products among its operands.
  // In the three-valued model that leg is the unknown value in every cycle,
  // so its product is 0 where the select is 1 and unknown elsewhere. Where
  // the OR is 1, another product is 1, and each of those holds the other
  // leg; where it is 0, the select is 1 and the product of select and leg
  // is 0. So the multiplexer is known only where it has the value of its
  // other leg. The operators of the model are monotonic: a known value stays
  // when an unknown operand becomes known (Bryant and Seger, "Formal
  // verification of digital circuits using symbolic ternary system models",
  // CAV 1990, sections 1.1 and 2). With such operators, logic that agrees
  // with other logic wherever that one is known, and reads no further
  // signal, may take its place in any design: the design then agrees with
  // the first one wherever that one is known (Brand, Bergamaschi and Stok,
  // "Be careful with don't cares", ICCAD 1995, section 3.2, definition 4 and
  // theorem 1). So where two outputs are equal with the other leg in that
  // place, a known 0 never meets a known 1: a known value found with unknown
  // parts holds whatever stands in for them (Scholl and Becker, "Checking
  // equivalence for partial implementations", DAC 2001, section 2.1). The
  // two later articles state this for logic between registers; over the
  // cycles it follows by induction, as the next value of a register is such
  // logic.
  const auto otherLeg = [&](Edge a, Edge b) -> Edge {
    constexpr size_t kProducts = 4;
    constexpr size_t kOperands = 4;
    const auto& logic = machine.logic;
    const auto isProduct = [&](Edge edge) {
      return nodeOf(edge) >= machine.firstGate && !logic.isDifference(nodeOf(edge));
    };
    // The products of the OR, each by its two operands.
    std::vector<std::array<Edge, 2>> products;
    std::vector<Edge> open{a, b};
    while (!open.empty()) {
      const Edge edge = open.back();
      open.pop_back();
      if (!isProduct(edge) || products.size() + open.size() >= kProducts) return kNone;
      if (isInverted(edge)) {
        open.push_back(logic.left(nodeOf(edge)) ^ 1u);
        open.push_back(logic.right(nodeOf(edge)) ^ 1u);
      } else {
        products.push_back({logic.left(nodeOf(edge)), logic.right(nodeOf(edge))});
      }
    }
    const auto unknown = [&](Edge edge) {
      return nodeOf(edge) < unknownForGood.size() && unknownForGood[nodeOf(edge)] != 0;
    };
    // The one operand of a product that is not unknown for good, where the
    // others are. kNone otherwise.
    const auto besideUnknown = [&](const std::array<Edge, 2>& product) -> Edge {
      std::vector<Edge> operands;
      std::vector<Edge> parts{product[0], product[1]};
      while (!parts.empty()) {
        const Edge part = parts.back();
        parts.pop_back();
        if (isProduct(part) && !isInverted(part)) {
          parts.push_back(logic.left(nodeOf(part)));
          parts.push_back(logic.right(nodeOf(part)));
        } else if (std::find(operands.begin(), operands.end(), part) == operands.end()) {
          operands.push_back(part);
        }
        if (operands.size() + parts.size() > kOperands) return kNone;
      }
      Edge beside = kNone;
      for (const Edge operand : operands) {
        if (unknown(operand)) continue;
        if (beside != kNone) return kNone;
        beside = operand;
      }
      return operands.size() < 2 ? kNone : beside;
    };
    for (size_t p = 0; p < products.size(); ++p) {
      const Edge beside = besideUnknown(products[p]);
      if (beside == kNone) continue;
      const Edge select = beside ^ 1u;
      for (size_t q = 0; q < products.size(); ++q) {
        for (size_t j = 0; j < 2 && q != p; ++j) {
          if (products[q][j] != select) continue;
          const Edge leg = products[q][1 - j];
          bool held = true;
          for (size_t r = 0; r < products.size(); ++r) {
            held = held && (r == p || r == q || products[r][0] == leg || products[r][1] == leg);
          }
          if (held) return leg;
        }
      }
    }
    return kNone;
  };
  const auto read = [&](BoolExpr* root) -> Edge {
    stack.assign({root});
    while (!stack.empty()) {
      BoolExpr* expr = stack.back();
      if (edges.contains(expr)) {
        stack.pop_back();
        continue;
      }
      const Op op = expr->getOp();
      if (op == Op::VAR) {
        const size_t symbol = expr->getId();
        edges.emplace(expr, symbol == 0 ? kFalse : symbol == 1 ? kTrue : leafOf.at(symbol));
        stack.pop_back();
        continue;
      }
      if (op != Op::NOT && op != Op::AND && op != Op::OR && op != Op::XOR) {
        readable = false;
        return kFalse;
      }
      const auto left = edges.find(expr->getLeft());
      const auto right = op == Op::NOT ? left : edges.find(expr->getRight());
      if (left == edges.end() || right == edges.end()) {
        if (left == edges.end()) stack.push_back(expr->getLeft());
        if (op != Op::NOT && right == edges.end()) stack.push_back(expr->getRight());
        continue;
      }
      const Edge a = left->second, b = right->second;
      // An OR, or the AND of the complements of its operands.
      const Edge flip = op == Op::AND ? 1u : 0u;
      Edge result = op == Op::AND || op == Op::OR ? otherLeg(a ^ flip, b ^ flip) : kNone;
      if (result != kNone) {
        result ^= flip;
      } else {
        result = op == Op::NOT   ? a ^ 1u
                 : op == Op::AND ? machine.logic.conjunction(a, b)
                 : op == Op::OR  ? machine.logic.conjunction(a ^ 1u, b ^ 1u) ^ 1u
                                 : machine.logic.difference(a, b);
      }
      edges.emplace(expr, result);
      stack.pop_back();
    }
    return edges.at(root);
  };
  machine.outputs.resize(problem.observedOutputExprs0.size());
  for (auto& entry : machine.registers) {
    if (!readable || machine.logic.size() > nodeLimit) return false;
    entry.next = read(transitionOf.at(entry.symbol));
  }
  for (size_t i = 0; i < input.outputs.size() && i < machine.outputs.size(); ++i) {
    if (!open(i)) continue;
    const Edge a = read(input.outputs[i].first);
    machine.outputs[i].emplace_back(a, read(input.outputs[i].second));
  }
  if (!readable || machine.logic.size() > nodeLimit) return false;
  const auto registerOf = [&](size_t symbol) {
    const auto it = leafOf.find(symbol);
    return it == leafOf.end() || !machine.isRegister(nodeOf(it->second)) ? kNone : nodeOf(it->second) - 1;
  };
  for (const auto& rails : problem.dualRailStatePairs) {
    const auto one = assigned.find(rails.mayBeOne);
    const auto zero = assigned.find(rails.mayBeZero);
    if (one == assigned.end() || zero == assigned.end() || one->second == zero->second) continue;
    if (const uint32_t at = registerOf(rails.mayBeOne); at != kNone) {
      machine.registers[at].start = one->second ? 1 : 0;
    } else if (const uint32_t other = registerOf(rails.mayBeZero); other != kNone) {
      machine.registers[other].start = zero->second ? 1 : 0;
    }
  }
  for (const auto& bits : input.namedRegisters) {
    CodedRegister group;
    for (const size_t symbol : bits) {
      if (const uint32_t at = registerOf(symbol); at != kNone) group.registers.push_back(at);
    }
    if (group.registers.size() > 1) machine.coded.push_back(std::move(group));
  }
  machine.otherOutput.resize(machine.registers.size());
  std::iota(machine.otherOutput.begin(), machine.otherOutput.end(), 0u);
  for (const auto& [output, other] : input.flopOutputs) {
    const uint32_t a = registerOf(output), b = registerOf(other);
    // A register is one of a pair; an output that nothing reads is no register here.
    if (a == kNone || b == kNone || machine.otherOutput[a] != a || machine.otherOutput[b] != b) continue;
    machine.otherOutput[a] = b;
    machine.otherOutput[b] = a;
  }
  const size_t nodes = machine.logic.size();
  machine.stateOnly.assign(nodes, 1);
  machine.designs.assign(nodes, 0);
  machine.readData.assign(nodes, 0);
  std::vector<uint8_t> readsMemory(nodes, 0);
  for (uint32_t node = 1; node < nodes; ++node) {
    if (machine.isRegister(node)) {
      machine.designs[node] = machine.registers[node - 1].second ? 2 : 1;
      readsMemory[node] = problem.memoryCells.contains(machine.registers[node - 1].symbol);
      machine.readData[node] = problem.memoryReadData.contains(machine.registers[node - 1].symbol);
    } else if (node < machine.firstGate) {
      machine.stateOnly[node] = 0;
    } else {
      const uint32_t a = nodeOf(machine.logic.left(node)), b = nodeOf(machine.logic.right(node));
      machine.stateOnly[node] = machine.stateOnly[a] & machine.stateOnly[b];
      machine.designs[node] = machine.designs[a] | machine.designs[b];
      readsMemory[node] = readsMemory[a] | readsMemory[b];
      machine.readData[node] = readsMemory[node];
    }
  }
  return true;
}

// Many small queries: no inprocessing.
struct QuerySolver : SATSolverWrapper {
  explicit QuerySolver(Config::SolverType solverType)
      : SATSolverWrapper(assumptionSolverTypeFor(solverType)) {
    configureForSecPdrQuery();
  }
};

int newLiteral(SATSolverWrapper& solver) { return solver.newVar() + 2; }

// Clauses of the gate `out` over the literals of its operands.
void encodeGate(SATSolverWrapper& solver, bool difference, int out, int a, int b) {
  if (difference) {
    solver.addClause({-out, a, b});
    solver.addClause({-out, -a, -b});
    solver.addClause({out, -a, b});
    solver.addClause({out, a, -b});
  } else {
    solver.addClause({-out, a});
    solver.addClause({-out, b});
    solver.addClause({out, -a, -b});
  }
}

// The codes a register of a few bits holds, by induction on its own
// next-state functions with every other register and input free: every code
// but the start one is a candidate for a code never held, and falls when a
// step leads to it (Flanagan and Leino, "Houdini, an annotation assistant for
// ESC/Java", 2000, section 3; van Eijk, "Formal methods for the verification
// of digital circuits", PhD thesis, TU Eindhoven, 1997, section 6.3, for a
// group of registers taken on its own, with all other registers as inputs).
// The start code moves on while some held code
// does not lead back to it. Narrow registers go first: unused codes are those
// of a state register of a few bits, and the search ends at its work limit.
size_t findHeldCodes(Machine& machine, Config::SolverType solverType, const StateSignalLimits& limits) {
  size_t queries = 0;
  uint64_t work = 0;
  std::vector<char> found(machine.coded.size(), 0);
  std::vector<size_t> order(machine.coded.size());
  for (size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return machine.coded[a].registers.size() < machine.coded[b].registers.size();
  });
  using Code = std::vector<uint8_t>;
  for (const size_t at : order) {
    auto& group = machine.coded[at];
    if (group.registers.size() > limits.codeBits || work >= limits.codeWork) continue;
    QuerySolver solver(solverType);
    std::unordered_map<uint32_t, int> literals;
    std::vector<uint32_t> stack;
    const int zero = newLiteral(solver);
    solver.addClause({-zero});
    literals.emplace(0, zero);
    const auto encode = [&](Edge edge) {
      stack.assign({nodeOf(edge)});
      while (!stack.empty()) {
        const uint32_t node = stack.back();
        if (literals.contains(node)) {
          stack.pop_back();
          continue;
        }
        if (!machine.logic.isGate(node)) {
          literals.emplace(node, newLiteral(solver));
          stack.pop_back();
          continue;
        }
        const Edge left = machine.logic.left(node), right = machine.logic.right(node);
        const auto a = literals.find(nodeOf(left)), b = literals.find(nodeOf(right));
        if (a == literals.end() || b == literals.end()) {
          if (a == literals.end()) stack.push_back(nodeOf(left));
          if (b == literals.end()) stack.push_back(nodeOf(right));
          continue;
        }
        const int out = newLiteral(solver);
        encodeGate(solver, machine.logic.isDifference(node), out,
                   isInverted(left) ? -a->second : a->second,
                   isInverted(right) ? -b->second : b->second);
        literals.emplace(node, out);
        stack.pop_back();
      }
      const int literal = literals.at(nodeOf(edge));
      return isInverted(edge) ? -literal : literal;
    };
    std::vector<int> now, next;
    for (const uint32_t at : group.registers) now.push_back(encode(edgeOf(at + 1)));
    for (const uint32_t at : group.registers) next.push_back(encode(machine.registers[at].next));
    const auto match = [&](const std::vector<int>& bits, const Code& code) {
      const int result = newLiteral(solver);
      std::vector<int> other{result};
      for (size_t b = 0; b < bits.size(); ++b) {
        const int literal = code[b] != 0 ? bits[b] : -bits[b];
        solver.addClause({-result, literal});
        other.push_back(-literal);
      }
      solver.addClause(other);
      return result;
    };
    const auto codeOf = [&](const std::vector<int>& bits) {
      Code code;
      for (const int literal : bits) code.push_back(solver.getLiteralValue(literal) ? 1 : 0);
      return code;
    };
    std::map<Code, std::pair<int, int>> matches;
    const auto matchesOf = [&](const Code& code) {
      const auto [it, added] = matches.try_emplace(code);
      if (added) it->second = {match(now, code), match(next, code)};
      return it->second;
    };
    // Can the register step from one of `from` to a code outside `outside`, or
    // to one of `into`?
    const auto step = [&](const std::set<Code>& from, const std::set<Code>* outside,
                          const std::set<Code>* into) {
      const int query = newLiteral(solver);
      std::vector<int> clause{-query};
      for (const auto& code : from) clause.push_back(matchesOf(code).first);
      solver.addClause(clause);
      if (outside != nullptr) {
        for (const auto& code : *outside) solver.addClause({-query, -matchesOf(code).second});
      }
      if (into != nullptr) {
        clause.assign({-query});
        for (const auto& code : *into) clause.push_back(matchesOf(code).second);
        solver.addClause(clause);
      }
      ++queries;
      work += literals.size();
      return solver.solveWithAssumptionsStatus({query}, 100000, 10000000, kNoTickLimit);
    };
    using Status = SATSolverWrapper::SolveStatus;
    Code start(group.registers.size(), 0);
    std::set<Code> held;
    bool decided = true;
    while (decided) {
      held = {start};
      Status status = Status::Sat;
      while (held.size() <= limits.heldCodes && work < limits.codeWork &&
             (status = step(held, &held, nullptr)) == Status::Sat) {
        held.insert(codeOf(next));
      }
      decided = status == Status::Unsat && held.size() <= limits.heldCodes && work < limits.codeWork;
      std::set<Code> back{start}, open = held;
      open.erase(start);
      while (decided && !open.empty() && work < limits.codeWork &&
             (status = step(open, nullptr, &back)) == Status::Sat) {
        const Code code = codeOf(now);
        back.insert(code);
        open.erase(code);
      }
      decided = decided && status != Status::Unknown && work < limits.codeWork;
      if (!decided || open.empty()) break;
      start = *open.begin();
    }
    const bool all = group.registers.size() < 7 && held.size() == size_t{1} << group.registers.size();
    if (!decided || all) continue;
    group.held.assign(held.begin(), held.end());
    found[at] = 1;
  }
  std::vector<CodedRegister> kept;
  for (size_t i = 0; i < found.size(); ++i) {
    if (found[i] != 0) kept.push_back(std::move(machine.coded[i]));
  }
  machine.coded = std::move(kept);
  return queries;
}

// The registers without a boot value that keep a 1 once they have it and do
// not keep a 0 likewise: a register that only loads a 1, and a register that
// loads from such ones. Such a register is unknown until it is 1 and never a
// known 0, so logic synthesis may put the constant 1 in its place, and the
// design with the constant then behaves like the other one from a power-up
// state with the register at 1 (Pixley, Singhal, Aziz and Brayton,
// "Multi-level synthesis for safe replaceability", ICCAD 1994, definitions 7
// and 8). The reference state gives it 1 where it is unknown, and there it
// stands with the constant for as long as the rounds find that to hold.
// Nothing else follows from this search.
//
// Both constants are guessed for such a register, and a guess stands when a
// step keeps it with no boot state taking part (Lu and Cheng, "IChecker: an
// efficient checker for inductive invariants", HLDVT 2006, section II:
// constant candidates of either value, kept over two time frames to which no
// initial state is applied). The registers that keep a 0 come first, in three
// values: the largest set whose next values are a known 0 with the set at 0,
// every input and every other register unknown (a known value of the
// three-valued model holds for every value of the unknown ones: Bryant and
// Seger, "Formal verification of digital circuits using symbolic ternary
// system models", CAV 1990). Of the others, a register keeps a 1 when no
// step takes it from 1 to 0 and some step takes it from 0 to 1, with those at
// 0, the ones found before at 1 and all else free. The solver answers that;
// single steps from random states come first and show most of the registers
// that leave a 1 (van Eijk, IEEE TCAD 19(7), 2000, section V: a value seen
// in random simulation decides directly that a guess is false; the guess
// that a signal is a constant is tested by random simulation in Lu, Wang,
// Cheng, Moondanos and Hanna, "A signal correlation guided circuit-SAT
// solver", J. UCS 10(12), 2004, section 2.1). A step the solver finds for
// one register is tried on all (Kuehlmann, "Dynamic transition relation
// simplification for bounded property checking", ICCAD 2004, section 5.2:
// the simulation vectors are random at first, and an assignment that the
// solver finds joins them; section 6.2: over a step from a free state). A
// register is asked again when one that it reads was found. The search ends
// at its work limit.
//
// The two outputs of a flop that has both are two registers here and one
// storage element with an inverter in the cell (Raffelsieper, "Cell Libraries
// and Verification", PhD thesis, TU Eindhoven, 2011, section 2.3). They have
// one value in every step of the search, the solver's and the random ones,
// and are found together: a state with the two apart is none of the flop,
// and logic that reads both outputs may give any value there.
size_t findHeldOnes(Machine& machine, Config::SolverType solverType, const StateSignalLimits& limits) {
  constexpr size_t kPasses = 256;
  constexpr size_t kWords = 512;
  constexpr size_t kSolverNodes = size_t{1} << 20;
  constexpr size_t kGain = 8;
  constexpr size_t kMaxSkip = 63;
  const size_t registers = machine.registers.size();
  const uint32_t nodes = static_cast<uint32_t>(machine.logic.size());
  machine.heldOnes.assign(registers, 0);
  // The registers the search is about, then those of them that keep a 0.
  std::vector<uint8_t> open(registers, 0);
  for (size_t i = 0; i < registers; ++i) {
    open[i] = machine.registers[i].start == kUnknown ? 1 : 0;
  }
  for (const auto& group : machine.coded) {
    for (const uint32_t at : group.registers) open[at] = 0;
  }
  std::vector<uint8_t> keepsZero = open;
  {
    std::vector<uint8_t> one(nodes, 1), zero(nodes, 1);
    bool stable = false;
    for (size_t pass = 0; pass < kPasses && !stable; ++pass) {
      one[0] = 0;
      for (size_t i = 0; i < registers; ++i) one[i + 1] = keepsZero[i] != 0 ? 0 : 1;
      for (uint32_t node = machine.firstGate; node < nodes; ++node) {
        const Edge left = machine.logic.left(node), right = machine.logic.right(node);
        const uint8_t a1 = isInverted(left) ? zero[nodeOf(left)] : one[nodeOf(left)];
        const uint8_t a0 = isInverted(left) ? one[nodeOf(left)] : zero[nodeOf(left)];
        const uint8_t b1 = isInverted(right) ? zero[nodeOf(right)] : one[nodeOf(right)];
        const uint8_t b0 = isInverted(right) ? one[nodeOf(right)] : zero[nodeOf(right)];
        if (machine.logic.isDifference(node)) {
          one[node] = (a1 & b0) | (a0 & b1);
          zero[node] = (a1 & b1) | (a0 & b0);
        } else {
          one[node] = a1 & b1;
          zero[node] = a0 | b0;
        }
      }
      stable = true;
      for (size_t i = 0; i < registers; ++i) {
        if (keepsZero[i] == 0) continue;
        const Edge next = machine.registers[i].next;
        if ((isInverted(next) ? zero[nodeOf(next)] : one[nodeOf(next)]) == 0) continue;
        keepsZero[i] = 0;
        stable = false;
      }
    }
    if (!stable) return 0;
  }

  // One step in the solver: the registers that keep a 0 at 0, the ones found
  // at 1, every other register and every input free. The solver is renewed
  // when it has grown: an answer costs by the size of all it holds.
  std::unique_ptr<QuerySolver> solver;
  std::vector<int> literalOf(nodes, 0);
  size_t encoded = 0;
  std::vector<uint32_t> stack;
  const auto renew = [&]() {
    solver = std::make_unique<QuerySolver>(solverType);
    std::fill(literalOf.begin(), literalOf.end(), 0);
    literalOf[0] = newLiteral(*solver);
    solver->addClause({-literalOf[0]});
    encoded = 1;
  };
  renew();
  const auto encode = [&](Edge edge) {
    stack.assign({nodeOf(edge)});
    while (!stack.empty()) {
      const uint32_t node = stack.back();
      if (literalOf[node] != 0) {
        stack.pop_back();
        continue;
      }
      if (machine.logic.isGate(node)) {
        const Edge left = machine.logic.left(node), right = machine.logic.right(node);
        const int a = literalOf[nodeOf(left)], b = literalOf[nodeOf(right)];
        if (a == 0 || b == 0) {
          if (a == 0) stack.push_back(nodeOf(left));
          if (b == 0) stack.push_back(nodeOf(right));
          continue;
        }
        literalOf[node] = newLiteral(*solver);
        encodeGate(*solver, machine.logic.isDifference(node), literalOf[node], isInverted(left) ? -a : a,
                   isInverted(right) ? -b : b);
      } else {
        const uint32_t other = machine.isRegister(node) ? machine.otherOutput[node - 1] + 1 : node;
        literalOf[node] = literalOf[other] != 0 ? literalOf[other] : newLiteral(*solver);
        if (machine.isRegister(node) && keepsZero[node - 1] != 0) solver->addClause({-literalOf[node]});
        if (machine.isRegister(node) && machine.heldOnes[node - 1] != 0) solver->addClause({literalOf[node]});
      }
      ++encoded;
      stack.pop_back();
    }
    return isInverted(edge) ? -literalOf[nodeOf(edge)] : literalOf[nodeOf(edge)];
  };
  size_t queries = 0;
  uint64_t work = 0;
  using Status = SATSolverWrapper::SolveStatus;
  // Can register `i` step from `from` to the other value?
  const auto leaves = [&](size_t i, bool from) {
    if (encoded > kSolverNodes) renew();
    const int now = encode(edgeOf(static_cast<uint32_t>(i + 1)));
    const int next = encode(machine.registers[i].next);
    ++queries;
    work += encoded;
    return solver->solveWithAssumptionsStatus({from ? now : -now, from ? -next : next}, 100000, 10000000,
                                              kNoTickLimit);
  };
  std::vector<uint32_t> found;
  std::mt19937_64 random(1);
  std::vector<uint64_t> words(nodes);
  std::vector<uint8_t> falls(registers), reads(nodes);
  const auto asked = [&](size_t i) { return open[i] != 0 && keepsZero[i] == 0 && machine.heldOnes[i] == 0; };
  // One step from the 64 states in `words`: the number of registers asked
  // about that were seen to leave a 1 for the first time.
  const auto step = [&]() {
    words[0] = 0;
    for (size_t i = 0; i < registers; ++i) {
      if (machine.otherOutput[i] < i) words[i + 1] = words[machine.otherOutput[i] + 1];
      if (keepsZero[i] != 0) words[i + 1] = 0;
      if (machine.heldOnes[i] != 0) words[i + 1] = kAllPatterns;
    }
    for (uint32_t node = machine.firstGate; node < nodes; ++node) {
      const Edge left = machine.logic.left(node), right = machine.logic.right(node);
      const uint64_t x = words[nodeOf(left)] ^ (isInverted(left) ? kAllPatterns : 0);
      const uint64_t y = words[nodeOf(right)] ^ (isInverted(right) ? kAllPatterns : 0);
      words[node] = machine.logic.isDifference(node) ? x ^ y : x & y;
    }
    size_t seen = 0;
    for (size_t i = 0; i < registers; ++i) {
      if (falls[i] != 0 || !asked(i)) continue;
      const Edge next = machine.registers[i].next;
      const uint64_t after = words[nodeOf(next)] ^ (isInverted(next) ? kAllPatterns : 0);
      falls[i] = (words[i + 1] & ~after) != 0 ? 1 : 0;
      seen += falls[i];
    }
    return seen;
  };
  // The step the solver found for register `i`, and steps that differ from it
  // in one register or input that the register reads (Mishchenko et al.,
  // ICCAD 2006, section 3.1); what it does not read is random.
  std::vector<uint32_t> stamp(nodes, 0), cone;
  uint32_t stamps = 0;
  const auto neighbours = [&](size_t i) {
    for (uint32_t node = 1; node < machine.firstGate; ++node) words[node] = random();
    ++stamps;
    cone.assign({static_cast<uint32_t>(i + 1)});
    stamp[i + 1] = stamps;
    stack.assign({nodeOf(machine.registers[i].next)});
    while (!stack.empty()) {
      const uint32_t node = stack.back();
      stack.pop_back();
      if (node == 0 || stamp[node] == stamps) continue;
      stamp[node] = stamps;
      if (machine.logic.isGate(node)) {
        stack.push_back(nodeOf(machine.logic.left(node)));
        stack.push_back(nodeOf(machine.logic.right(node)));
      } else {
        cone.push_back(node);
      }
    }
    for (const uint32_t node : cone) words[node] = solver->getLiteralValue(literalOf[node]) ? kAllPatterns : 0;
    for (int p = 1; p < 64; ++p) words[cone[random() % cone.size()]] ^= uint64_t{1} << p;
    return step();
  };
  for (bool first = true; (first || !found.empty()) && work < limits.heldWork; first = false) {
    std::fill(falls.begin(), falls.end(), 0);
    for (size_t word = 0; word < kWords; ++word) {
      for (uint32_t node = 1; node < machine.firstGate; ++node) words[node] = random();
      step();
    }
    std::fill(reads.begin(), reads.end(), first ? 1 : 0);
    for (const uint32_t i : found) reads[i + 1] = 1;
    for (uint32_t node = machine.firstGate; node < nodes && !first; ++node) {
      reads[node] = reads[nodeOf(machine.logic.left(node))] | reads[nodeOf(machine.logic.right(node))];
    }
    found.clear();
    // A step found for one register shows more of them, when it is tried on
    // all; less often while it shows few.
    size_t skip = 0, wait = 0;
    for (size_t i = 0; i < registers && work < limits.heldWork; ++i) {
      if (falls[i] != 0 || !asked(i) || reads[nodeOf(machine.registers[i].next)] == 0) continue;
      const Status down = leaves(i, true);
      if (down == Status::Sat && wait != 0) {
        --wait;
      } else if (down == Status::Sat) {
        const size_t seen = neighbours(i);
        skip = seen >= kGain ? 0 : std::min(2 * skip + 1, kMaxSkip);
        wait = skip;
      }
      if (down != Status::Unsat || leaves(i, false) != Status::Sat) continue;
      machine.heldOnes[i] = 1;
      found.push_back(static_cast<uint32_t>(i));
      solver->addClause({literalOf[i + 1]});
      if (const uint32_t other = machine.otherOutput[i]; asked(other)) {
        machine.heldOnes[other] = 1;
        found.push_back(other);
      }
    }
  }
  return queries;
}

// Signals that have the same value, or the opposite one, in every state they
// were split by. All start in one class, with the polarity of the first state
// (van Eijk, "Sequential equivalence checking based on structural
// similarities", IEEE TCAD 19(7), 2000, equation 4; Kuehlmann, "Dynamic
// transition relation simplification for bounded property checking", ICCAD
// 2004, section 5.2, algorithm 3: all vertices in one cluster, each with the
// polarity of the first bit of its simulation vector); each word of values
// splits the classes and is then dropped. Members stay in circuit order.
class Partition {
 public:
  Partition(const std::vector<uint32_t>& items, size_t itemCount)
      : leader_(itemCount), next_(itemCount, kNone), previous_(itemCount, kNone), phase_(itemCount, 0) {
    for (uint32_t item = 0; item < itemCount; ++item) leader_[item] = edgeOf(item);
    for (size_t i = 1; i < items.size(); ++i) {
      leader_[items[i]] = edgeOf(items.front());
      next_[items[i - 1]] = items[i];
      previous_[items[i]] = items[i - 1];
    }
  }

  // Splits every class by a word of values per item.
  bool refine(const std::vector<uint64_t>& words) {
    if (!phased_) {
      for (uint32_t item = 0; item < leader_.size(); ++item) phase_[item] = words[item] & 1;
      for (uint32_t item = 0; item < leader_.size(); ++item) lead(item, nodeOf(leader_[item]));
      phased_ = true;
    }
    leaving_.clear();
    for (uint32_t item = 0; item < leader_.size(); ++item) {
      const Edge leader = leader_[item];
      if (words[item] != (words[nodeOf(leader)] ^ -uint64_t{leader & 1u})) leaving_.push_back(item);
    }
    changes_ += leaving_.empty() ? 0 : 1;
    // What leaves a class with one word of values is a class again.
    parts_.clear();
    for (const uint32_t item : leaving_) {
      unlink(item);
      const uint64_t word = words[item] ^ (phase_[item] != 0 ? kAllPatterns : 0);
      const auto [part, added] = parts_.try_emplace({nodeOf(leader_[item]), word}, std::pair{item, item});
      if (added) {
        leader_[item] = edgeOf(item);
        continue;
      }
      auto& [first, last] = part->second;
      next_[last] = item;
      previous_[item] = last;
      last = item;
      lead(item, first);
    }
    return !leaving_.empty();
  }

  void remove(uint32_t item) {
    if (alone(item)) return;
    ++changes_;
    if (leaderOf(item) == item) {
      const uint32_t first = next_[item];
      for (uint32_t other = first; other != kNone; other = next_[other]) lead(other, first);
    }
    unlink(item);
    leader_[item] = edgeOf(item);
  }

  // The first member of the class of an item, and the member after an item.
  uint32_t leaderOf(uint32_t item) const { return nodeOf(leader_[item]); }
  uint32_t after(uint32_t item) const { return next_[item]; }
  bool alone(uint32_t item) const { return leaderOf(item) == item && next_[item] == kNone; }
  // Whether the item is the complement of its class.
  bool phase(uint32_t item) const { return phase_[item] != 0; }
  // How often a class lost a member.
  size_t changes() const { return changes_; }
  // The first members of the classes with more than one.
  std::vector<uint32_t> classes() const {
    std::vector<uint32_t> result;
    for (uint32_t item = 0; item < leader_.size(); ++item) {
      if (leaderOf(item) == item && next_[item] != kNone) result.push_back(item);
    }
    return result;
  }

 private:
  void lead(uint32_t item, uint32_t leader) {
    leader_[item] = invertIf(edgeOf(leader), phase_[item] != phase_[leader]);
  }

  void unlink(uint32_t item) {
    if (previous_[item] != kNone) next_[previous_[item]] = next_[item];
    if (next_[item] != kNone) previous_[next_[item]] = previous_[item];
    next_[item] = previous_[item] = kNone;
  }

  struct PartHash {
    size_t operator()(const std::pair<uint32_t, uint64_t>& key) const {
      const uint64_t mixed = (key.second ^ (uint64_t{key.first} << 32) ^ key.first) * 0x9E3779B97F4A7C15ULL;
      return static_cast<size_t>(mixed ^ (mixed >> 29));
    }
  };

  // The first member of the class of an item, with the item's polarity to it.
  std::vector<Edge> leader_;
  std::vector<uint32_t> next_, previous_;
  std::vector<uint8_t> phase_;
  bool phased_ = false;
  size_t changes_ = 0;
  std::vector<uint32_t> leaving_;
  std::unordered_map<std::pair<uint32_t, uint64_t>, std::pair<uint32_t, uint32_t>, PartHash> parts_;
};

// One class of the relation: registers that hold one value, or opposite ones,
// and gates that compute it from registers. The leader is the constant or the
// first register.
struct RelationClass {
  uint32_t leader = 0;
  std::vector<uint32_t> registers;
  std::vector<uint32_t> gates;
  bool operator==(const RelationClass&) const = default;
};

// The registers and the gates that read registers only, at most a given
// number of them, each with the registers it reads.
struct NarrowGates {
  // Per node how many registers it reads, 0 for a node that is not of this
  // kind, and where they start in `registers`.
  std::vector<uint8_t> count;
  std::vector<uint32_t> first;
  std::vector<uint32_t> registers;

  bool holds(uint32_t node) const { return !count.empty() && count[node] != 0; }
  const uint32_t* begin(uint32_t node) const { return registers.data() + first[node]; }
  const uint32_t* end(uint32_t node) const { return begin(node) + count[node]; }
};

NarrowGates narrowGates(const Machine& machine, size_t most) {
  const uint32_t nodes = static_cast<uint32_t>(machine.logic.size());
  NarrowGates narrow;
  narrow.count.assign(nodes, 0);
  narrow.first.assign(nodes, 0);
  std::vector<uint32_t> both;
  for (uint32_t node = 1; node < machine.firstInput(); ++node) {
    narrow.first[node] = static_cast<uint32_t>(narrow.registers.size());
    narrow.registers.push_back(node);
    narrow.count[node] = 1;
  }
  for (uint32_t node = machine.firstGate; node < nodes; ++node) {
    const uint32_t a = nodeOf(machine.logic.left(node)), b = nodeOf(machine.logic.right(node));
    if (narrow.count[a] == 0 || narrow.count[b] == 0) continue;
    both.clear();
    std::set_union(narrow.begin(a), narrow.end(a), narrow.begin(b), narrow.end(b), std::back_inserter(both));
    if (both.size() > most) continue;
    narrow.first[node] = static_cast<uint32_t>(narrow.registers.size());
    narrow.registers.insert(narrow.registers.end(), both.begin(), both.end());
    narrow.count[node] = static_cast<uint8_t>(both.size());
  }
  return narrow;
}

class Prover {
 public:
  Prover(const Machine& machine, Config::SolverType solverType, const StateSignalLimits& limits)
      : machine_(machine), logic_(machine.logic), solverType_(solverType),
        limits_(limits), random_(1) {
    nodes_ = static_cast<uint32_t>(logic_.size());
    for (uint32_t node = machine.firstGate; node < nodes_; ++node) {
      if (machine.stateOnly[node] != 0) laterNode_.push_back(node);
    }
    laterItem_.assign(nodes_, kNone);
    // The gates that read registers only are members a second time, as they
    // are one cycle later (Kuehlmann, "Dynamic transition relation
    // simplification for bounded property checking", ICCAD 2004, sections 5.2
    // and 6.3: the vertices of all time frames start in one cluster, and a
    // vertex may be merged with one of another time frame).
    std::vector<uint32_t> items;
    for (uint32_t node = 0; node < nodes_; ++node) {
      if (machine.readData[node] != 0) continue;
      if (node < machine.firstInput() || node >= machine.firstGate) items.push_back(node);
    }
    for (uint32_t i = 0; i < laterNode_.size(); ++i) {
      laterItem_[laterNode_[i]] = nodes_ + i;
      if (machine.readData[laterNode_[i]] == 0) items.push_back(nodes_ + i);
    }
    partition_ = std::make_unique<Partition>(items, nodes_ + laterNode_.size());
    state_.assign(machine.registers.size(), 0);
    inputs_.assign(machine.inputs, 0);
    for (uint32_t g = 0; g < machine.coded.size(); ++g) {
      for (const uint32_t at : machine.coded[g].registers) codedOf_.emplace(at, g);
    }
    provedEqualTo_.assign(nodes_, kNone);
    provedBefore_.assign(nodes_, kNone);
    if (limits_.relationSupport != 0) narrow_ = narrowGates(machine, limits_.relationSupport);
  }

  void chooseStart();
  bool settleStart(size_t frames);
  bool prove();
  size_t chosenStartBits() const { return chosenStartBits_; }
  size_t rounds() const { return rounds_; }
  size_t fullRounds() const { return fullRounds_; }
  bool provesOutput(size_t output);

 private:
  enum class Answer { Equal, Different, Unknown };

  // Simulation.
  // The patterns in which the state has a code the register holds.
  uint64_t heldIn(const CodedRegister& group) const {
    uint64_t holds = 0;
    for (const auto& code : group.held) {
      uint64_t same = kAllPatterns;
      for (size_t b = 0; b < code.size() && same != 0; ++b) {
        same &= state_[group.registers[b]] ^ (code[b] != 0 ? 0 : kAllPatterns);
      }
      holds |= same;
    }
    return holds;
  }
  void drawInputs(size_t set);
  void evaluate();
  void advance();
  bool refineFrame();
  bool simulate(size_t set, size_t frames);

  // The relation.
  std::vector<RelationClass> selectRelation() const;
  void findBase();
  bool round(bool reuse);
  enum class Start { Holds, Changed, Open };
  Start startHolds();

  // The logic of one round.
  void buildLeaves();
  void markUnchanged();
  Edge resolve(Edge edge) const {
    const Edge target = target_[nodeOf(edge)];
    return target == kNone ? edge : invertIf(target, isInverted(edge));
  }
  bool phase(uint32_t item) const { return partition_->phase(item); }
  // The value of an edge now, and of a signal that reads registers only one
  // cycle later.
  Edge now(Edge edge) const { return invertIf(image_[nodeOf(edge)], isInverted(edge)); }
  Edge later(Edge edge) const {
    const uint32_t node = nodeOf(edge);
    return invertIf(node == 0                    ? kFalse
                    : machine_.isRegister(node) ? now(machine_.registers[node - 1].next)
                                                : image_[laterItem_[node]],
                    isInverted(edge));
  }
  Edge place(uint32_t item, Edge edge);
  // A pair is not asked again with a limit that left it undecided.
  static uint64_t pairOf(uint32_t item, uint32_t other) { return (uint64_t{item} << 32) | other; }
  void addFact(uint32_t leaf, Edge edge);

  Answer ask(Edge a, Edge b, int64_t conflicts);
  Answer askWindow(Edge a, Edge b, size_t own, size_t common, int64_t conflicts, bool& complete);
  Answer askDiagrams(Edge a, Edge b, const std::vector<uint32_t>& inside, bool complete);
  Answer askComplete(Edge a, Edge b, int64_t conflicts);
  int literalOf(SATSolverWrapper& solver, Edge edge);
  void close(SATSolverWrapper& solver, std::vector<uint32_t>& stack, std::vector<uint32_t>* later = nullptr,
             bool own = false);
  bool learn(const std::vector<std::pair<uint32_t, bool>>& model);

  const Machine& machine_;
  const LogicGraph& logic_;
  const Config::SolverType solverType_;
  const StateSignalLimits limits_;
  std::mt19937_64 random_;
  // States of the solver simulated so far: picks the weight set of the next.
  size_t learned_ = 0;

  uint32_t nodes_ = 0;
  // Signals one cycle later: gates that read registers only.
  std::vector<uint32_t> laterNode_;
  std::vector<uint32_t> laterItem_;
  std::unique_ptr<Partition> partition_;

  std::vector<uint64_t> state_, inputs_, values_, previous_;
  bool hasPrevious_ = false;
  size_t frames_ = 0;

  std::vector<RelationClass> relation_;
  std::vector<uint32_t> classOfRegister_;
  // Nodes the gates of the relation read, in order.
  std::vector<uint32_t> relationCone_;
  std::vector<uint64_t> coneValues_;

  // The merged logic of the round: per item its edge, per node of the merged
  // graph the older edge it was proved equal to.
  LogicGraph merged_;
  std::vector<Edge> image_;
  std::vector<Edge> target_;
  // Whether a node of the merged graph was asked against its class already.
  std::vector<uint8_t> asked_;
  // What the round before leaves for this one: per register the first signal
  // of its class and the group of registers that gates and unused codes tie it
  // to, with the size of the group; the relation itself; per signal the one a
  // query proved it equal to; and per node whether the relation says about
  // the registers of its logic what it said in the round before.
  std::vector<uint32_t> previousLeader_;
  // What tied registers together in the round before: per class with gates,
  // by its first signal, the gates and the registers they read; the gates of
  // the constant's class, in order; and per register whether a tie read it.
  struct Tie {
    std::vector<uint32_t> gates;
    std::vector<uint32_t> registers;
  };
  std::unordered_map<uint32_t, Tie> previousTies_;
  std::vector<uint32_t> previousZeroGates_;
  std::vector<uint8_t> previousTied_;
  std::vector<uint32_t> provedEqualTo_, provedBefore_;
  std::vector<uint8_t> unchanged_;
  // Whether this round took an answer of the round before, and the rounds run
  // because the one before them had.
  bool tookAnswer_ = false;
  size_t fullRounds_ = 0;
  // Per leaf of the merged graph, the machine node it stands for, the class it
  // leads, and edges that have its value by the relation.
  std::vector<uint32_t> leafNode_;
  std::vector<uint32_t> leafClass_;
  std::unordered_map<uint32_t, std::vector<Edge>> facts_;
  std::unordered_multimap<uint32_t, uint32_t> codedOf_;
  // Per leaf, the classes that restrict it: several gates of them read it, or
  // one does and a register of the class has unused codes.
  std::unordered_map<uint32_t, std::vector<uint32_t>> restricting_;
  // Per leaf, the signals over it that the relation holds at 0.
  std::unordered_map<uint32_t, std::vector<Edge>> zeroFacts_;
  // The gates that read registers only, at most limits_.relationSupport of
  // them.
  NarrowGates narrow_;
  // Per leaf, whether the relation or an unused code says anything about it.
  std::vector<uint8_t> constrained_;
  std::vector<Edge> registerLeaf_;
  // Signals of this round not decided against the first one of their class,
  // and the pairs no query decided.
  std::vector<uint32_t> open_;
  // The pairs the limit of the sweep left undecided: signals of the sweep, and
  // next values of members.
  std::unordered_set<uint64_t> undecided_;
  std::unordered_set<uint64_t> hard_;
  // Per leaf, whether the round's state of the whole relation gives it a
  // value, and the value.
  std::vector<uint8_t> inBase_, base_;
  // Registers unknown at boot that the start state gives a value.
  size_t chosenStartBits_ = 0;

  // Query scratch.
  std::vector<uint32_t> stamp_;
  std::vector<uint8_t> side_;
  std::vector<int> literal_;
  uint32_t epoch_ = 0;

  size_t rounds_ = 0;
};

// The inputs of one frame. A fixed list of weight sets is gone through one
// after another: several sets of random patterns with different
// distributions (Wunderlich, "Multiple distributions for biased random test
// patterns", ITC 1988, section 1). In a set every input differs from its bit
// of a reference word with one probability, as the conjunction of some random
// words gives it (Case, "On invariants to characterize the state space for
// sequential logic synthesis and formal verification", PhD thesis, UC
// Berkeley, 2009, section 2.3.3.2): a half first, then a quarter, an eighth
// and a sixteenth with the reference all 0 and all 1, then sets with a
// reference of their own, another one for each of the 64 patterns of a word,
// and a sixteenth, a 64th or a 256th. In the last ones an input mostly keeps
// its value from frame to frame, in every pattern another one (Pomeranz and
// Reddy, "Built-in generation of weighted test sequences for synchronous
// sequential circuits", DATE 2000, section 1: under a weight assignment an
// input of weight 0 or 1 is held for all its patterns, one of weight 0.5 is
// random). A counter behind an enable or a reset then gets to count: with
// every input at a half a reset input keeps the run near its first state
// (Brayton, Een and Mishchenko, "Using speculation for sequential
// equivalence checking", IWLS 2012, section 3). The list and its references
// are our choice.
void Prover::drawInputs(size_t set) {
  struct WeightSet {
    uint8_t reference;
    uint8_t words;
  };
  static constexpr std::array<WeightSet, 10> kSets{
      {{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {0, 4}, {1, 4}, {2, 4}, {2, 6}, {2, 8}}};
  const WeightSet weights = set < 7 ? kSets[set] : kSets[7 + (set - 7) % 3];
  for (size_t i = 0; i < inputs_.size(); ++i) {
    uint64_t word = random_();
    for (uint8_t k = 1; k < weights.words; ++k) word &= random_();
    uint64_t reference = weights.reference == 1 ? kAllPatterns : 0;
    if (weights.reference == 2) {
      uint64_t pick = (set * 0x9E3779B97F4A7C15ULL) ^ (i * 0xC4CEB9FE1A85EC53ULL);
      pick ^= pick >> 31;
      pick *= 0xFF51AFD7ED558CCDULL;
      // The first pattern takes the top bit.
      reference = (pick << 1) | (pick >> 63);
    }
    inputs_[i] = reference ^ word;
  }
}

void Prover::evaluate() {
  values_.resize(nodes_);
  values_[0] = 0;
  std::copy(state_.begin(), state_.end(), values_.begin() + 1);
  std::copy(inputs_.begin(), inputs_.end(), values_.begin() + machine_.firstInput());
  uint64_t* const values = values_.data();
  const auto read = [values](Edge edge) { return values[nodeOf(edge)] ^ -uint64_t{edge & 1u}; };
  for (uint32_t node = machine_.firstGate; node < nodes_; ++node) {
    const Edge left = logic_.left(node), right = logic_.right(node);
    const uint64_t a = read(left), b = read(right);
    // No branch: which gate comes next is hard to predict.
    const uint64_t differs = -uint64_t{left > right};
    values[node] = ((a ^ b) & differs) | (a & b & ~differs);
  }
  ++frames_;
}

void Prover::advance() {
  for (size_t i = 0; i < state_.size(); ++i) {
    const Edge next = machine_.registers[i].next;
    state_[i] = values_[nodeOf(next)] ^ (isInverted(next) ? kAllPatterns : 0);
  }
}

// Splits the classes by the frame before this one; signals one cycle later
// than it take their values from this one.
bool Prover::refineFrame() {
  bool changed = false;
  if (hasPrevious_) {
    previous_.resize(nodes_ + laterNode_.size());
    for (size_t i = 0; i < laterNode_.size(); ++i) previous_[nodes_ + i] = values_[laterNode_[i]];
    changed = partition_->refine(previous_);
  }
  previous_.swap(values_);
  hasPrevious_ = true;
  return changed;
}

bool Prover::simulate(size_t set, size_t frames) {
  bool changed = false;
  for (size_t frame = 0; frame < frames; ++frame) {
    drawInputs(set);
    evaluate();
    advance();
    changed |= refineFrame();
  }
  return changed;
}

// The state the classes take their polarity from. The model runs from the
// boot state under the weight sets in turn (van Eijk, "Sequential equivalence
// checking based on structural similarities", IEEE TCAD 19(7), 2000, section
// V: sequential simulation of the product machine with random input
// vectors), first with three values, a register without a boot value unknown
// (settleStart). With every register known after that run, its last state is
// taken. Otherwise a register still unknown gets 0 (Baumgartner, Mony,
// Paruthi, Kanzelman and Janssen, "Scalable sequential equivalence checking
// across arbitrary design transformations", ICCD 2006, section II: the state
// after reset, with 0 for the values it leaves open), a register with unused
// codes a code it holds, and the 0/1 model runs on from there for as long
// again; the last state of its first pattern is taken. All signals then
// stand in one class, each with the value it has in this state. Any state is
// allowed here: the relation is only looked for, and a start state that
// satisfies it is asked for at the end (Kuehlmann, "Dynamic transition
// relation simplification for bounded property checking", ICCAD 2004, section
// 5.2, algorithm 3: the polarities come from a random simulation vector; van
// Eijk, "Formal methods for the verification of digital circuits", PhD
// thesis, TU Eindhoven, 1997, section 4.4.2: the refinement may start from
// another relation than the one the initial values give).
//
// Why not 0 at boot (our observation): the two designs can then go through
// cycles before the reset in which their states do not match, a one-hot
// state register at no state against a state number 0, and registers that
// the reset does not reach differ from then on. Unknown, they stay unknown
// in both designs and get the same value.
void Prover::chooseStart() {
  constexpr size_t kStartSets = 8;
  const bool settled = settleStart(kStartSets * limits_.weightSetFrames);
  // A register with unused codes starts in one it holds.
  for (const auto& group : machine_.coded) {
    const uint64_t holds = heldIn(group);
    for (size_t b = 0; b < group.registers.size(); ++b) {
      uint64_t& word = state_[group.registers[b]];
      word = (word & holds) | (group.held.front()[b] != 0 ? ~holds : 0);
    }
  }
  for (size_t frame = 0; !settled && frame < kStartSets * limits_.weightSetFrames; ++frame) {
    drawInputs(frame / limits_.weightSetFrames);
    evaluate();
    advance();
  }
  for (uint64_t& word : state_) word = (word & 1u) != 0 ? kAllPatterns : 0;
  // One class: every signal with its value in this state, the inputs at 0.
  std::fill(inputs_.begin(), inputs_.end(), 0);
  hasPrevious_ = false;
  for (size_t frame = 0; frame < 2; ++frame) {
    evaluate();
    advance();
    refineFrame();
  }
  hasPrevious_ = false;
}

// A three-valued run from the boot state under the inputs of the 0/1 run, a
// register without a boot value unknown: per signal one word of patterns
// that may be 1 and one that may be 0. Of the states of the first pattern,
// the one with the most known registers is taken, the latest of them, and a
// register unknown there as 0 (Pomeranz, "On the generation of scan-based
// test sets with reachable states for testing under functional operation
// conditions", DAC 2004, section 2: random vectors simulated with three
// values from the all-unspecified state, and the state with the most
// specified values kept; Rudnick, Patel, Greenstein and Niermann,
// "Sequential circuit test generation in a genetic algorithm framework", DAC
// 1994, section III.B: the number of flip-flops set to a known value). True
// when every register is known: the state is then the one the 0/1 model
// reaches under these inputs from any state, as a known value of the
// three-valued model holds for every value of the unknown ones (Bryant and
// Seger, "Formal verification of digital circuits using symbolic ternary
// system models", CAV 1990, section 1: monotonicity).
bool Prover::settleStart(size_t frames) {
  const size_t registers = machine_.registers.size();
  std::vector<uint64_t> one(nodes_), zero(nodes_), bestOne, bestZero;
  for (size_t i = 0; i < registers; ++i) {
    const uint8_t start = machine_.registers[i].start;
    one[i + 1] = start == 0 ? 0 : kAllPatterns;
    zero[i + 1] = start == 1 ? 0 : kAllPatterns;
  }
  one[0] = 0;
  zero[0] = kAllPatterns;
  std::vector<uint64_t> nextOne(registers), nextZero(registers);
  size_t best = 0;
  for (size_t frame = 0; frame < frames; ++frame) {
    drawInputs(frame / limits_.weightSetFrames);
    for (size_t i = 0; i < inputs_.size(); ++i) {
      one[machine_.firstInput() + i] = inputs_[i];
      zero[machine_.firstInput() + i] = ~inputs_[i];
    }
    for (uint32_t node = machine_.firstGate; node < nodes_; ++node) {
      const Edge left = logic_.left(node), right = logic_.right(node);
      const uint64_t a1 = isInverted(left) ? zero[nodeOf(left)] : one[nodeOf(left)];
      const uint64_t a0 = isInverted(left) ? one[nodeOf(left)] : zero[nodeOf(left)];
      const uint64_t b1 = isInverted(right) ? zero[nodeOf(right)] : one[nodeOf(right)];
      const uint64_t b0 = isInverted(right) ? one[nodeOf(right)] : zero[nodeOf(right)];
      if (left > right) {
        one[node] = (a1 & b0) | (a0 & b1);
        zero[node] = (a1 & b1) | (a0 & b0);
      } else {
        one[node] = a1 & b1;
        zero[node] = a0 | b0;
      }
    }
    size_t known = 0;
    for (size_t i = 0; i < registers; ++i) {
      const Edge next = machine_.registers[i].next;
      nextOne[i] = isInverted(next) ? zero[nodeOf(next)] : one[nodeOf(next)];
      nextZero[i] = isInverted(next) ? one[nodeOf(next)] : zero[nodeOf(next)];
      known += ((nextOne[i] ^ nextZero[i]) & 1u) != 0 ? 1 : 0;
    }
    std::copy(nextOne.begin(), nextOne.end(), one.begin() + 1);
    std::copy(nextZero.begin(), nextZero.end(), zero.begin() + 1);
    if (known >= best) {
      best = known;
      bestOne = nextOne;
      bestZero = nextZero;
    }
  }
  // A register that keeps a 1 and not a 0 has 1 where it is unknown.
  for (size_t i = 0; i < registers; ++i) {
    const bool known = ((bestOne[i] ^ bestZero[i]) & 1u) != 0;
    state_[i] = (known ? (bestOne[i] & 1u) != 0 : machine_.heldOnes[i] != 0) ? kAllPatterns : 0;
  }
  // The frames count as those of the 0/1 run they stand for.
  frames_ += frames;
  return best == registers;
}

// The classes that hold a register, and the constant's. The relation is one
// of signals, not of registers alone (van Eijk, "Sequential equivalence
// checking without state space traversal", DATE 1998, section 3: all signals
// of the product machine; Bjesse and Claessen, "SAT-based verification
// without state space traversal", FMCAD 2000, section 2: the signals are the
// logic over the state variables, and the two constants with them;
// Baumgartner, Mony, Paruthi, Kanzelman and Janssen, "Scalable sequential
// equivalence checking across arbitrary design transformations", ICCD 2006,
// section IV.A: classes of gates, and table I: gates at a constant). Of the
// gates, those take part that read registers only, and few of them; which
// ones is our choice, a part of the signals of the articles. The code of a
// state in the logic of one design, against a one-hot register of the other,
// is such a gate. They take part in every round: an equality that a round
// does not assume can be broken by a state of that round, and a class only
// ever splits. A gate of the constant's class with an operand in that class
// is left out, as the operand says the same (Lu and Cheng, "IChecker: an
// efficient checker for inductive invariants", HLDVT 2006, section III.A: a
// candidate that the constraints of the others already enforce gets none of
// its own). Where one of the designs has no register in a class, the first
// few of its gates stand for it as well, whatever they read.
std::vector<RelationClass> Prover::selectRelation() const {
  std::vector<RelationClass> relation;
  for (const uint32_t leader : partition_->classes()) {
    if (leader >= machine_.firstInput()) break;
    RelationClass entry;
    entry.leader = leader;
    uint32_t at = partition_->after(leader);
    for (; at != kNone && at < machine_.firstInput(); at = partition_->after(at)) entry.registers.push_back(at);
    uint8_t designs = entry.leader == 0 ? 3 : machine_.designs[entry.leader];
    for (const uint32_t node : entry.registers) designs |= machine_.designs[node];
    const uint32_t afterRegisters = at;
    if (designs != 3) {
      for (; at != kNone && at < nodes_ && entry.gates.size() < limits_.gatesPerClass; at = partition_->after(at)) {
        if (machine_.stateOnly[at] != 0 && (machine_.designs[at] & ~designs) != 0) entry.gates.push_back(at);
      }
    }
    if (limits_.relationSupport != 0) {
      const uint32_t constant = partition_->leaderOf(0);
      const size_t chosen = entry.gates.size();
      for (at = afterRegisters; at != kNone && at < nodes_; at = partition_->after(at)) {
        if (at < machine_.firstGate || !narrow_.holds(at)) continue;
        if (entry.leader == 0 && (partition_->leaderOf(nodeOf(logic_.left(at))) == constant ||
                                  partition_->leaderOf(nodeOf(logic_.right(at))) == constant)) {
          continue;
        }
        if (std::find(entry.gates.begin(), entry.gates.begin() + chosen, at) != entry.gates.begin() + chosen) continue;
        entry.gates.push_back(at);
      }
    }
    if (!entry.registers.empty() || !entry.gates.empty()) relation.push_back(std::move(entry));
  }
  return relation;
}

// `edge` has the value of the leaf in every state of the relation.
void Prover::addFact(uint32_t leaf, Edge edge) {
  facts_[leaf].push_back(edge);
  const uint32_t node = nodeOf(edge);
  if (node != 0 && !merged_.isGate(node)) {
    facts_[node].push_back(invertIf(edgeOf(leaf), isInverted(edge)));
  }
}

// One leaf per class of the relation, per register outside it and per input.
void Prover::buildLeaves() {
  merged_ = LogicGraph();
  image_.assign(nodes_ + laterNode_.size(), kNone);
  image_[0] = kFalse;
  leafNode_.assign(1, 0);
  leafClass_.assign(1, kNone);
  facts_.clear();
  classOfRegister_.assign(machine_.firstInput(), kNone);
  for (uint32_t c = 0; c < relation_.size(); ++c) {
    for (const uint32_t node : relation_[c].registers) classOfRegister_[node] = c;
    if (relation_[c].leader != 0) classOfRegister_[relation_[c].leader] = c;
  }
  for (uint32_t node = 1; node < machine_.firstGate; ++node) {
    const uint32_t c = node < machine_.firstInput() ? classOfRegister_[node] : kNone;
    if (c != kNone && relation_[c].leader != node) {
      image_[node] = invertIf(image_[relation_[c].leader],
                              phase(node) != phase(relation_[c].leader));
      continue;
    }
    image_[node] = edgeOf(merged_.addLeaf());
    leafNode_.push_back(node);
    leafClass_.push_back(c);
  }
  // The nodes the gates of the relation read.
  std::vector<uint8_t> needed(nodes_, 0);
  for (const auto& entry : relation_) {
    for (const uint32_t node : entry.gates) needed[node] = 1;
  }
  relationCone_.clear();
  for (uint32_t node = nodes_; node-- > machine_.firstGate;) {
    if (needed[node] == 0) continue;
    needed[nodeOf(logic_.left(node))] = 1;
    needed[nodeOf(logic_.right(node))] = 1;
    relationCone_.push_back(node);
  }
  std::reverse(relationCone_.begin(), relationCone_.end());
  // What the gates say about their classes, over the logic as it is.
  std::vector<Edge> plain(nodes_, kNone);
  std::copy_n(image_.begin(), machine_.firstGate, plain.begin());
  const auto read = [&plain](Edge edge) { return invertIf(plain[nodeOf(edge)], isInverted(edge)); };
  for (const uint32_t node : relationCone_) {
    plain[node] = merged_.same(logic_, node, read(logic_.left(node)), read(logic_.right(node)));
  }
  asked_.assign(merged_.size(), 0);
  std::fill_n(asked_.begin(), leafNode_.size(), 1);
  target_.assign(merged_.size(), kNone);
  std::vector<uint8_t> hasCode(machine_.firstInput(), 0);
  for (const auto& entry : codedOf_) hasCode[entry.first + 1] = 1;
  for (const auto& entry : relation_) {
    if (entry.leader == 0) continue;
    for (const uint32_t node : entry.gates) {
      const Edge leaf = invertIf(image_[entry.leader], phase(node) != phase(entry.leader));
      if (plain[node] != leaf) addFact(nodeOf(leaf), invertIf(plain[node], isInverted(leaf)));
    }
  }
  restricting_.clear();
  std::vector<uint32_t> seenIn(nodes_, kNone), stack;
  for (uint32_t c = 0; c < relation_.size(); ++c) {
    const auto& entry = relation_[c];
    if (entry.gates.empty()) continue;
    if (entry.leader != 0 && entry.gates.size() < 2 && hasCode[entry.leader] == 0 &&
        std::none_of(entry.registers.begin(), entry.registers.end(),
                     [&hasCode](uint32_t node) { return hasCode[node] != 0; })) {
      continue;
    }
    stack = entry.gates;
    while (!stack.empty()) {
      const uint32_t node = stack.back();
      stack.pop_back();
      if (node == 0 || seenIn[node] == c) continue;
      seenIn[node] = c;
      if (machine_.isRegister(node)) {
        if (nodeOf(image_[node]) != 0) {
          auto& classes = restricting_[nodeOf(image_[node])];
          if (classes.empty() || classes.back() != c) classes.push_back(c);
        }
        continue;
      }
      stack.push_back(nodeOf(logic_.left(node)));
      stack.push_back(nodeOf(logic_.right(node)));
    }
  }
  zeroFacts_.clear();
  for (const auto& entry : relation_) {
    if (entry.leader != 0) continue;
    std::unordered_set<uint32_t> seen;
    for (const uint32_t gate : entry.gates) {
      const Edge leaf = invertIf(kFalse, phase(gate) != phase(0));
      if (nodeOf(plain[gate]) == 0) continue;
      const Edge zero = invertIf(plain[gate], isInverted(leaf));
      seen.clear();
      stack.assign({nodeOf(zero)});
      while (!stack.empty()) {
        const uint32_t node = stack.back();
        stack.pop_back();
        if (node == 0 || !seen.insert(node).second) continue;
        if (!merged_.isGate(node)) {
          zeroFacts_[node].push_back(zero);
          continue;
        }
        stack.push_back(nodeOf(merged_.left(node)));
        stack.push_back(nodeOf(merged_.right(node)));
      }
    }
  }
  constrained_.assign(leafNode_.size(), 0);
  for (const auto& entry : facts_) constrained_[entry.first] = 1;
  for (const auto& entry : zeroFacts_) constrained_[entry.first] = 1;
  for (const auto& entry : restricting_) constrained_[entry.first] = 1;
  for (uint32_t node = 1; node < machine_.firstInput(); ++node) {
    if (hasCode[node] != 0) constrained_[nodeOf(image_[node])] = 1;
  }
}

// Marks the signals whose question is the one of the round before, so that
// its answer still stands: only what may have changed since the round before
// is asked again (Ng, Prasad, Mukherjee and Jain, "Solving the latch mapping
// problem in an industrial setting", DAC 2003, section 3.2.1: two nodes that
// were equal stay equal when the relation of the registers in their fan-in is
// the one of the round before; as there, a test on the structure stands for
// that condition, carried from the registers through their fan-out). Here the
// test is: every register the logic reads has the first signal of its class
// it had in the round before, and what the relation says besides about these
// registers is what it said then. That is the gates of the relation and the
// unused codes, which tie registers together. Registers that ties connect,
// directly or through other ties, form a group, and the test asks that no
// tie of the round before in the group was dropped, lost a gate or reads a
// register with another first signal. A tie that is new can only take states
// away. The values the registers of the logic can take together are then
// among those of the round before (our reading: two groups share no
// variable), and two signals that were equal on all of them still are. This
// saves time in the rounds on the way only: prove() ends with a round that
// asks everything, so no proof rests on it.
void Prover::markUnchanged() {
  const uint32_t registers = machine_.firstInput();
  const bool first = previousLeader_.size() != registers;
  std::vector<uint32_t> leader(registers, 0);
  for (uint32_t node = 1; node < registers; ++node) {
    const uint32_t c = classOfRegister_[node];
    leader[node] = c == kNone ? node : relation_[c].leader;
  }
  // Groups of first signals that ties connect, directly or through other
  // ties. The constant is no variable and connects nothing.
  std::vector<uint32_t> group(registers);
  std::iota(group.begin(), group.end(), 0);
  const auto find = [&group](uint32_t node) {
    while (group[node] != node) node = group[node] = group[group[node]];
    return node;
  };
  std::vector<uint8_t> tied(registers, 0);
  // Ties `node`, a register, to the registers tied before it; `anchor` is the
  // first signal that stands for them, 0 while there is none.
  const auto tie = [&](uint32_t& anchor, uint32_t node) {
    tied[node] = 1;
    const uint32_t signal = leader[node];
    if (signal == 0) return;
    if (anchor == 0) {
      anchor = signal;
    } else {
      group[find(signal)] = find(anchor);
    }
  };
  std::unordered_map<uint32_t, Tie> ties;
  std::vector<uint32_t> zeroGates;
  std::vector<uint32_t> seen(nodes_, kNone), stack;
  for (uint32_t c = 0; c < relation_.size(); ++c) {
    const auto& entry = relation_[c];
    if (entry.gates.empty()) continue;
    if (entry.leader == 0) {
      // Every gate of the constant's class is a tie of its own.
      for (const uint32_t gate : entry.gates) {
        zeroGates.push_back(gate);
        uint32_t anchor = 0;
        for (const uint32_t* at = narrow_.begin(gate); at != narrow_.end(gate); ++at) tie(anchor, *at);
      }
      continue;
    }
    Tie& entryTie = ties[entry.leader];
    entryTie.gates = entry.gates;
    uint32_t anchor = entry.leader;
    stack = entry.gates;
    while (!stack.empty()) {
      const uint32_t node = stack.back();
      stack.pop_back();
      if (node == 0 || seen[node] == c) continue;
      seen[node] = c;
      if (machine_.isRegister(node)) {
        entryTie.registers.push_back(node);
        tie(anchor, node);
        continue;
      }
      if (node < machine_.firstGate) continue;
      stack.push_back(nodeOf(logic_.left(node)));
      stack.push_back(nodeOf(logic_.right(node)));
    }
  }
  for (const auto& entry : machine_.coded) {
    uint32_t anchor = 0;
    for (const uint32_t at : entry.registers) tie(anchor, at + 1);
  }
  std::sort(zeroGates.begin(), zeroGates.end());
  // First signals with a tie of the round before that is no longer the same.
  // A tie that is new takes states away and needs no mark: only equal
  // answers are taken again.
  std::vector<uint8_t> dirty(registers, 0);
  if (!first) {
    for (const auto& [signal, before] : previousTies_) {
      const auto now = ties.find(signal);
      if (now != ties.end() && now->second.gates == before.gates) continue;
      dirty[leader[signal]] = 1;
      for (const uint32_t node : before.registers) dirty[leader[node]] = 1;
    }
    std::vector<uint32_t> gone;
    std::set_difference(previousZeroGates_.begin(), previousZeroGates_.end(), zeroGates.begin(), zeroGates.end(),
                        std::back_inserter(gone));
    for (const uint32_t gate : gone) {
      for (const uint32_t* at = narrow_.begin(gate); at != narrow_.end(gate); ++at) dirty[leader[*at]] = 1;
    }
    // A register that a tie read and that has another first signal now
    // changes the tie, for the signal it had and for the one it has.
    for (uint32_t node = 1; node < registers; ++node) {
      if (previousLeader_[node] == leader[node] || previousTied_[node] == 0) continue;
      dirty[leader[node]] = 1;
      dirty[previousLeader_[node]] = 1;
    }
  }
  std::vector<uint8_t> changed(registers, 0);
  for (uint32_t node = 1; node < registers; ++node) {
    if (dirty[node] != 0) changed[find(node)] = 1;
  }
  unchanged_.assign(nodes_, 1);
  for (uint32_t node = 1; node < registers; ++node) {
    const uint32_t signal = leader[node];
    unchanged_[node] = !first && previousLeader_[node] == signal && (signal == 0 || changed[find(signal)] == 0);
  }
  for (uint32_t node = machine_.firstGate; node < nodes_; ++node) {
    unchanged_[node] = unchanged_[nodeOf(logic_.left(node))] & unchanged_[nodeOf(logic_.right(node))];
  }
  previousLeader_ = std::move(leader);
  previousTies_ = std::move(ties);
  previousZeroGates_ = std::move(zeroGates);
  previousTied_ = std::move(tied);
  // Only the answers of the round before are taken again.
  provedBefore_.swap(provedEqualTo_);
  provedEqualTo_.assign(nodes_, kNone);
}

// The edge that stands for `item`, whose gate is `edge` in the merged graph.
// Gates are taken from the inputs on, and a new one is asked against the
// first signal of its class: it takes that signal's place once a query has
// proved the two equal (Mishchenko, Chatterjee, Brayton and Een,
// "Improvements to combinational equivalence checking", ICCAD 2006, section
// 3.1). The two may be equal only under the relation the round assumes. The
// place is therefore taken in the graph of this round only, where the
// relation is assumed throughout (Lu and Cheng, "IChecker: an efficient
// checker for inductive invariants", HLDVT 2006, section III.B, algorithm
// III.4: a pair proved with all the constraints simplifies the model the next
// pairs are asked on; Kuehlmann, "Dynamic transition relation simplification
// for bounded property checking", ICCAD 2004, section 4.1, equation 8: logic
// simplified under a condition is, together with that condition, the logic
// itself).
Edge Prover::place(uint32_t item, Edge edge) {
  target_.resize(merged_.size(), kNone);
  asked_.resize(merged_.size(), 0);
  if (std::exchange(asked_[nodeOf(edge)], 1) != 0) return resolve(edge);
  // The signal a query of the round before proved this one equal to stands
  // for it again, where the questions of both are still the same.
  const uint32_t before = item < nodes_ ? provedBefore_[item] : kNone;
  if (before != kNone && unchanged_[item] != 0 && unchanged_[before] != 0 && image_[before] != kNone &&
      partition_->leaderOf(before) == partition_->leaderOf(item)) {
    const Edge result = invertIf(image_[before], phase(before) != phase(item));
    provedEqualTo_[item] = before;
    tookAnswer_ = true;
    if (result != edge) target_[nodeOf(edge)] = invertIf(result, isInverted(edge));
    return result;
  }
  for (;;) {
    uint32_t leader = partition_->leaderOf(item);
    while (leader < item && image_[leader] == kNone) leader = partition_->after(leader);
    if (leader >= item) return edge;
    const Edge target = invertIf(image_[leader], phase(leader) != phase(item));
    if (target == edge) return edge;
    const auto merge = [&](uint32_t with) {
      const Edge result = invertIf(image_[with], phase(with) != phase(item));
      target_[nodeOf(edge)] = invertIf(result, isInverted(edge));
      if (item < nodes_ && with < nodes_) provedEqualTo_[item] = with;
      return result;
    };
    const auto askOnce = [&](uint32_t other, Edge with) {
      if (undecided_.contains(pairOf(item, other))) return Answer::Unknown;
      const Answer answer = ask(with, edge, limits_.sweepConflicts);
      if (answer == Answer::Unknown) undecided_.insert(pairOf(item, other));
      return answer;
    };
    switch (askOnce(leader, target)) {
      case Answer::Equal:
        return merge(leader);
      case Answer::Different:
        if (partition_->leaderOf(item) == partition_->leaderOf(leader)) {
          partition_->remove(item);
          return edge;
        }
        continue;
      case Answer::Unknown: {
        // Other signals of the class that were not decided against its first
        // one either may be equal to this one.
        size_t tries = 0;
        bool split = false;
        for (size_t i = open_.size(); i-- > 0 && tries < 4 && !split;) {
          const uint32_t other = open_[i];
          if (partition_->leaderOf(other) != partition_->leaderOf(item)) continue;
          if (undecided_.contains(pairOf(item, other))) continue;
          ++tries;
          const Edge with = invertIf(image_[other], phase(other) != phase(item));
          if (with == edge) return edge;
          const Answer answer = askOnce(other, with);
          if (answer == Answer::Equal) return merge(other);
          split = answer == Answer::Different;
        }
        if (split) continue;
        open_.push_back(item);
        return edge;
      }
    }
  }
}

// Clauses that give `edge` a literal; its gate is not encoded.
int Prover::literalOf(SATSolverWrapper& solver, Edge edge) {
  const uint32_t node = nodeOf(edge);
  if (stamp_[node] != epoch_) {
    stamp_[node] = epoch_;
    side_[node] = 0;
    literal_[node] = 0;
  }
  if (literal_[node] == 0) literal_[node] = newLiteral(solver);
  return isInverted(edge) ? -literal_[node] : literal_[node];
}

// Whether two edges are equal: a small window of the logic next to them
// first, then a larger one, then all of it (Biere, Fazekas, Fleury and
// Froleyks, "Clausal equivalence sweeping", FMCAD 2024, section III: sweeping
// in the bounded environment of a variable, with the bound raised later and
// the size limited; Baumgartner, Mony, Paruthi, Kanzelman and Janssen,
// "Scalable sequential equivalence checking across arbitrary design
// transformations", ICCD 2006, section IV.B: a cut near the target with
// inputs in place of the gates behind it, refined where that is too coarse).
// The sizes and the conflict limits are our choice.
Prover::Answer Prover::ask(Edge a, Edge b, int64_t conflicts) {
  stamp_.resize(merged_.size(), 0);
  side_.resize(merged_.size(), 0);
  literal_.resize(merged_.size(), 0);
  struct Window {
    size_t own, common;
    int64_t conflicts;
  };
  constexpr std::array<Window, 2> windows{{{100, 0, 200}, {1000, 60, 1000}}};
  for (size_t level = 0; level < windows.size(); ++level) {
    bool complete = false;
    const Answer answer =
        askWindow(a, b, windows[level].own, windows[level].common, windows[level].conflicts, complete);
    if (answer == Answer::Equal || (answer == Answer::Different && complete)) return answer;
    if (complete) break;
  }
  return askComplete(a, b, conflicts);
}

// Whether two edges are equal, judged by the logic next to them: gates that
// only one of the two reads come first, and where the window ends its signals
// are free (Kuehlmann and Krohm, "Equivalence checking using cuts and heaps",
// DAC 1997). Equal is final; a difference is one only when nothing was left
// out.
Prover::Answer Prover::askWindow(Edge a, Edge b, size_t own, size_t common, int64_t conflicts,
                                 bool& complete) {
  ++epoch_;
  std::vector<uint32_t> heap, inside;
  const auto reach = [&](uint32_t node, uint8_t side) {
    if (stamp_[node] != epoch_) {
      stamp_[node] = epoch_;
      side_[node] = side;
      literal_[node] = 0;
      heap.push_back(node);
      std::push_heap(heap.begin(), heap.end());
    } else {
      side_[node] |= side;
    }
  };
  reach(nodeOf(a), 1);
  reach(nodeOf(b), 2);
  complete = true;
  std::vector<uint32_t> leaves;
  while (!heap.empty()) {
    std::pop_heap(heap.begin(), heap.end());
    const uint32_t node = heap.back();
    heap.pop_back();
    if (!merged_.isGate(node)) {
      if (node != 0) {
        leaves.push_back(node);
        if (constrained_[node] != 0) complete = false;
      }
      continue;
    }
    size_t& left = side_[node] == 3 ? common : own;
    if (left == 0) {
      complete = false;
      continue;
    }
    --left;
    inside.push_back(node);
    reach(nodeOf(merged_.left(node)), side_[node]);
    reach(nodeOf(merged_.right(node)), side_[node]);
  }
  QuerySolver solver(solverType_);
  for (const uint32_t node : inside) {
    encodeGate(solver, merged_.isDifference(node), literalOf(solver, edgeOf(node)),
               literalOf(solver, merged_.left(node)), literalOf(solver, merged_.right(node)));
  }
  const auto constant = [&](Edge edge) { return nodeOf(edge) == 0; };
  if (constant(a) || constant(b)) {
    const Edge other = constant(a) ? b : a;
    const bool value = isInverted(constant(a) ? a : b);
    const int literal = literalOf(solver, other);
    solver.addClause({value ? -literal : literal});
  } else {
    const int x = literalOf(solver, a), y = literalOf(solver, b);
    solver.addClause({x, y});
    solver.addClause({-x, -y});
  }
  const auto status = solver.solveWithAssumptionsStatus({}, conflicts, 100000000, kNoTickLimit);
  if (status == SATSolverWrapper::SolveStatus::Unsat) return Answer::Equal;
  if (status == SATSolverWrapper::SolveStatus::Unknown) {
    const Answer answer = common == 0 ? Answer::Unknown : askDiagrams(a, b, inside, complete);
    if (answer == Answer::Unknown) complete = false;
    return answer;
  }
  if (!complete) return Answer::Different;
  std::vector<std::pair<uint32_t, bool>> model;
  for (const uint32_t leaf : leaves) {
    if (literal_[leaf] != 0) model.emplace_back(leaf, solver.getLiteralValue(literal_[leaf]));
  }
  return learn(model) ? Answer::Different : Answer::Unknown;
}

// The same question for a window the solver left undecided, by decision
// diagrams (Kuehlmann and Krohm, "Equivalence checking using cuts and heaps",
// DAC 1997, section 3): parity trees of two shapes are hard for the solver and
// small as diagrams. A variable takes its place in the order when a
// depth-first walk from `a` and then `b` first meets it (the order described
// in Aloul, Markov and Sakallah, "MINCE: a static global variable-ordering
// heuristic for SAT search and BDD manipulation", J.UCS 10(12), 2004, section
// 2.3).
Prover::Answer Prover::askDiagrams(Edge a, Edge b, const std::vector<uint32_t>& inside, bool complete) {
  DecisionDiagrams diagrams(40000);
  std::unordered_map<uint32_t, uint32_t> functions{{0, DecisionDiagrams::kZero}};
  const std::unordered_set<uint32_t> gates(inside.begin(), inside.end());
  std::vector<uint32_t> variables, stack{nodeOf(b), nodeOf(a)};
  std::unordered_set<uint32_t> seen;
  while (!stack.empty()) {
    const uint32_t node = stack.back();
    stack.pop_back();
    if (node == 0 || !seen.insert(node).second) continue;
    if (!gates.contains(node)) {
      functions.emplace(node, diagrams.variable(static_cast<uint32_t>(variables.size())));
      variables.push_back(node);
      continue;
    }
    stack.push_back(nodeOf(merged_.right(node)));
    stack.push_back(nodeOf(merged_.left(node)));
  }
  const auto read = [&](Edge edge) {
    const uint32_t function = functions.at(nodeOf(edge));
    return isInverted(edge) ? diagrams.difference(function, DecisionDiagrams::kOne) : function;
  };
  // The window lists its gates from the highest number down.
  for (size_t i = inside.size(); i-- > 0;) {
    const uint32_t node = inside[i];
    const uint32_t left = read(merged_.left(node)), right = read(merged_.right(node));
    functions[node] = merged_.isDifference(node) ? diagrams.difference(left, right)
                                                 : diagrams.conjunction(left, right);
    if (functions[node] == kNone) break;
  }
  if (!functions.contains(nodeOf(a)) || !functions.contains(nodeOf(b))) return Answer::Unknown;
  const uint32_t differs = diagrams.difference(read(a), read(b));
  if (differs == kNone) return Answer::Unknown;
  if (differs == DecisionDiagrams::kZero) return Answer::Equal;
  if (!complete) return Answer::Different;
  std::vector<std::pair<uint32_t, bool>> model;
  for (const auto& [level, value] : diagrams.satisfy(differs)) model.emplace_back(variables[level], value);
  return learn(model) ? Answer::Different : Answer::Unknown;
}

// Encodes the cones of the nodes in `stack` with everything the relation and
// the held codes say about their leaves.
// With `later` the leaves met are put there, and what the relation says about
// them is left out; with `own` the leaves in `stack` itself are not.
void Prover::close(SATSolverWrapper& solver, std::vector<uint32_t>& stack, std::vector<uint32_t>* later,
                   bool own) {
  // side_ marks what is encoded already.
  const auto want = [&](Edge edge) {
    const int literal = literalOf(solver, edge);
    if (side_[nodeOf(edge)] == 0) {
      side_[nodeOf(edge)] = 1;
      stack.push_back(nodeOf(edge));
    }
    return literal;
  };
  std::unordered_set<uint32_t> groups;
  std::vector<uint32_t> todo;
  todo.swap(stack);
  for (const uint32_t node : todo) want(edgeOf(node));
  if (own) {
    for (const uint32_t node : todo) side_[node] = 2;
  }
  while (!stack.empty()) {
    const uint32_t node = stack.back();
    stack.pop_back();
    if (node == 0) {
      solver.addClause({-literal_[0]});
      continue;
    }
    if (merged_.isGate(node)) {
      const int a = want(merged_.left(node)), b = want(merged_.right(node));
      encodeGate(solver, merged_.isDifference(node), literal_[node], a, b);
      continue;
    }
    if (later != nullptr && side_[node] != 2) {
      later->push_back(node);
      continue;
    }
    if (const auto facts = facts_.find(node); facts != facts_.end()) {
      for (const Edge edge : facts->second) {
        const int other = want(edge);
        solver.addClause({-literal_[node], other});
        solver.addClause({literal_[node], -other});
      }
    }
    if (const auto classes = restricting_.find(node); classes != restricting_.end()) {
      for (const uint32_t c : classes->second) want(image_[relation_[c].leader]);
    }
    if (const auto zeros = zeroFacts_.find(node); zeros != zeroFacts_.end()) {
      for (const Edge edge : zeros->second) solver.addClause({-want(edge)});
    }
    // The registers this leaf stands for, and their codes.
    const auto addCodes = [&](uint32_t registerNode) {
      const auto [begin, end] = codedOf_.equal_range(registerNode - 1);
      for (auto it = begin; it != end; ++it) {
        if (!groups.insert(it->second).second) continue;
        const auto& group = machine_.coded[it->second];
        std::vector<int> bits;
        for (const uint32_t at : group.registers) bits.push_back(want(image_[at + 1]));
        std::vector<int> any;
        for (const auto& code : group.held) {
          const int holds = newLiteral(solver);
          for (size_t b = 0; b < bits.size(); ++b) {
            solver.addClause({-holds, code[b] != 0 ? bits[b] : -bits[b]});
          }
          any.push_back(holds);
        }
        solver.addClause(any);
      }
    };
    const uint32_t c = leafClass_[node];
    if (machine_.isRegister(leafNode_[node])) addCodes(leafNode_[node]);
    if (c != kNone) {
      for (const uint32_t member : relation_[c].registers) addCodes(member);
    }
  }
}

Prover::Answer Prover::askComplete(Edge a, Edge b, int64_t conflicts) {
  ++epoch_;
  QuerySolver solver(solverType_);
  const int x = literalOf(solver, a), y = literalOf(solver, b);
  solver.addClause({x, y});
  solver.addClause({-x, -y});
  std::vector<uint32_t> stack{nodeOf(a), nodeOf(b)}, leaves, further;
  close(solver, stack, &leaves);
  // In steps: the logic alone, then with what the relation says about the
  // leaves of the logic, then with all it says. An equal answer of a step
  // is final, as for a window: the step knew less than the relation. Most
  // answers need little of it (the order of the steps is our arrangement).
  // The steps before the last get a tenth of the conflicts each, so a hard
  // question costs little more than one.
  const auto said = [this](const std::vector<uint32_t>& of) {
    return std::any_of(of.begin(), of.end(), [this](uint32_t leaf) { return constrained_[leaf] != 0; });
  };
  const auto equalSoFar = [&] {
    return solver.solveWithAssumptionsStatus({}, std::max<int64_t>(conflicts / 10, 1), 100000000, kNoTickLimit) ==
           SATSolverWrapper::SolveStatus::Unsat;
  };
  if (said(leaves)) {
    if (equalSoFar()) return Answer::Equal;
    for (const uint32_t leaf : leaves) side_[leaf] = 0;
    close(solver, leaves, &further, true);
    if (said(further)) {
      if (equalSoFar()) return Answer::Equal;
      for (const uint32_t leaf : further) side_[leaf] = 0;
      close(solver, further);
    }
  }
  const auto status = solver.solveWithAssumptionsStatus({}, conflicts, 100000000, kNoTickLimit);
  if (status == SATSolverWrapper::SolveStatus::Unsat) return Answer::Equal;
  if (status == SATSolverWrapper::SolveStatus::Unknown) return Answer::Unknown;
  std::vector<std::pair<uint32_t, bool>> model;
  const auto readState = [&] {
    model.clear();
    for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
      if (stamp_[leaf] == epoch_ && literal_[leaf] != 0) {
        model.emplace_back(leaf, solver.getLiteralValue(literal_[leaf]));
      }
    }
  };
  readState();
  if (learn(model)) return Answer::Different;
  // The state of the question and the round's state of the rest need not
  // make a state of the relation: a register outside the question that
  // follows its logic can break what the relation says about it elsewhere.
  // Then the question is asked once more, with the whole relation (the
  // correspondence condition of Bjesse and Claessen, FMCAD 2000, section 2).
  // Nothing of the state found before is used.
  std::vector<uint32_t> rest;
  for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
    if (constrained_[leaf] != 0) rest.push_back(leaf);
  }
  close(solver, rest);
  const auto whole = solver.solveWithAssumptionsStatus({}, conflicts, 100000000, kNoTickLimit);
  if (whole == SATSolverWrapper::SolveStatus::Unsat) return Answer::Equal;
  if (whole == SATSolverWrapper::SolveStatus::Unknown) return Answer::Unknown;
  readState();
  return learn(model) ? Answer::Different : Answer::Unknown;
}

// A state of the whole relation for the leaves it says something about, from
// one query over all of it: a state that satisfies the correspondence
// condition (Bjesse and Claessen, "SAT-based verification without state space
// traversal", FMCAD 2000, section 2). A later query encodes what the relation
// says about the leaves it reaches only, and its state is completed by this
// one. Where the two do not fit, that query goes on to the whole relation.
void Prover::findBase() {
  inBase_.assign(leafNode_.size(), 0);
  base_.assign(leafNode_.size(), 0);
  ++epoch_;
  stamp_.resize(merged_.size(), 0);
  side_.resize(merged_.size(), 0);
  literal_.resize(merged_.size(), 0);
  std::vector<uint32_t> stack;
  for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
    if (constrained_[leaf] != 0) stack.push_back(leaf);
  }
  if (stack.empty()) return;
  QuerySolver solver(solverType_);
  close(solver, stack);
  const auto status = solver.solveWithAssumptionsStatus({}, 1000000, 100000000, kNoTickLimit);
  if (status != SATSolverWrapper::SolveStatus::Sat) return;
  for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
    if (stamp_[leaf] != epoch_ || literal_[leaf] == 0) continue;
    inBase_[leaf] = 1;
    base_[leaf] = solver.getLiteralValue(literal_[leaf]) ? 1 : 0;
  }
}

// Splits the classes by a state of the relation and inputs the solver found
// (Burch and Singhal, "Robust latch mapping for combinational equivalence
// checking", ICCAD 1998, section 5: the state a failed check gives, and
// states that give every class one random bit): by the values there, in
// states that differ in one leaf (Mishchenko et al., ICCAD 2006, section
// 3.1), and in the states random inputs lead to from there. A leaf outside
// the query has the value of the round's state of the whole relation, or a
// random one where the relation says nothing about it. False when the state
// does not satisfy the whole relation.
bool Prover::learn(const std::vector<std::pair<uint32_t, bool>>& model) {
  std::vector<uint64_t> flips(model.size(), 0);
  if (!model.empty()) {
    for (int p = 1; p < 64; ++p) flips[random_() % model.size()] |= uint64_t{1} << p;
  }
  std::vector<uint8_t> given(relation_.size(), 0);
  const auto setClass = [&](const RelationClass& entry, uint64_t word) {
    // `word` is the value of the leader.
    if (entry.leader != 0) state_[entry.leader - 1] = word;
    for (const uint32_t node : entry.registers) {
      state_[node - 1] = word ^ (phase(node) != phase(entry.leader) ? kAllPatterns : 0);
    }
  };
  // One weight set for all frames of this state.
  const size_t set = learned_++ % limits_.weightSets;
  drawInputs(set);
  for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
    const uint32_t node = leafNode_[leaf];
    if (!machine_.isRegister(node)) continue;
    const uint64_t word = inBase_[leaf] == 0 ? random_() : base_[leaf] != 0 ? kAllPatterns : 0;
    if (const uint32_t c = leafClass_[leaf]; c != kNone) {
      setClass(relation_[c], word);
    } else {
      state_[node - 1] = word;
    }
  }
  for (const auto& entry : relation_) {
    if (entry.leader == 0) setClass(entry, 0);
  }
  for (size_t i = 0; i < model.size(); ++i) {
    const auto& [leaf, value] = model[i];
    const uint64_t word = (value ? kAllPatterns : 0) ^ flips[i];
    const uint32_t node = leafNode_[leaf];
    if (!machine_.isRegister(node)) {
      // Half of the patterns keep the inputs of the solver.
      uint64_t& input = inputs_[node - machine_.firstInput()];
      input = (word & 0xFFFFFFFFu) | (input & ~uint64_t{0xFFFFFFFFu});
    } else if (const uint32_t c = leafClass_[leaf]; c != kNone) {
      setClass(relation_[c], word);
      given[c] = 1;
    } else {
      state_[node - 1] = word;
    }
  }
  // A class outside the query follows its gate.
  coneValues_.resize(nodes_);
  const auto read = [&](Edge edge) {
    const uint32_t node = nodeOf(edge);
    const uint64_t word = node == 0 ? 0 : machine_.isRegister(node) ? state_[node - 1] : coneValues_[node];
    return word ^ (isInverted(edge) ? kAllPatterns : 0);
  };
  const auto evaluateCone = [&]() {
    for (const uint32_t node : relationCone_) {
      const uint64_t a = read(logic_.left(node)), b = read(logic_.right(node));
      coneValues_[node] = logic_.isDifference(node) ? a ^ b : a & b;
    }
  };
  bool settled = false;
  for (size_t pass = 0; pass < 4 && !settled; ++pass) {
    evaluateCone();
    settled = true;
    for (size_t c = 0; c < relation_.size(); ++c) {
      const auto& entry = relation_[c];
      if (given[c] != 0 || entry.gates.empty() || entry.leader == 0) continue;
      const uint32_t gate = entry.gates.front();
      const uint64_t word =
          coneValues_[gate] ^ (phase(gate) != phase(entry.leader) ? kAllPatterns : 0);
      if (word == state_[entry.leader - 1]) continue;
      setClass(entry, word);
      settled = false;
    }
  }
  // The last pass moved a class: the logic is read again, so that the check
  // below sees the state as it now stands.
  if (!settled) evaluateCone();
  // Patterns that do not satisfy the relation are dropped (Case, "On
  // invariants to characterize the state space for sequential logic synthesis
  // and formal verification", PhD thesis, UC Berkeley, 2009, section 2.5.2,
  // algorithm 10: patterns that fail the inductive hypothesis are masked).
  uint64_t bad = 0;
  for (const auto& entry : relation_) {
    const uint64_t word = (entry.leader == 0 ? 0 : state_[entry.leader - 1]) ^
                          (phase(entry.leader) ? kAllPatterns : 0);
    for (const uint32_t node : entry.registers) {
      bad |= word ^ state_[node - 1] ^ (phase(node) ? kAllPatterns : 0);
    }
    for (const uint32_t node : entry.gates) {
      bad |= word ^ coneValues_[node] ^ (phase(node) ? kAllPatterns : 0);
    }
  }
  for (const auto& group : machine_.coded) bad |= ~heldIn(group);
  hasPrevious_ = false;
  if ((bad & 1u) != 0) return false;
  if (bad != 0) {
    for (uint64_t& word : state_) word = (word & ~bad) | ((word & 1u) != 0 ? bad : 0);
  }
  evaluate();
  advance();
  refineFrame();
  // Up to 32 more cycles under random inputs, while they split a class (Mony,
  // Baumgartner, Mishchenko and Brayton, "Speculative reduction-based scalable
  // redundancy identification", DATE 2009, section 4, second enhancement: the
  // trace of an inductive step is extended by time steps with random inputs
  // to split more classes; the number of cycles is our choice). The
  // first one splits by the state itself, which satisfies the relation, and
  // the second by the state after it, where a register shows its next value:
  // both are always run.
  bool splits = true;
  for (size_t frame = 0; frame < 32 && (splits || frame < 2); ++frame) {
    splits = simulate(set, 1);
  }
  return true;
}

// One round: the relation is assumed for the current cycle and asked for the
// next one (van Eijk, TCAD 2000, equation 5). All formulas are built anew, and
// a register keeps its own leaf: what the relation says about its class is
// added as constraints. Answers of the round before stand with `reuse` only.
// True when every class holds.
bool Prover::round(bool reuse) {
  relation_ = selectRelation();
  ++rounds_;
  const size_t changesBefore = partition_->changes();
  buildLeaves();
  markUnchanged();
  if (!reuse) provedBefore_.assign(nodes_, kNone);
  tookAnswer_ = false;
  findBase();
  open_.clear();
  std::vector<uint32_t> classOfGate(nodes_, kNone);
  for (uint32_t c = 0; c < relation_.size(); ++c) {
    for (const uint32_t node : relation_[c].gates) classOfGate[node] = c;
  }
  for (uint32_t node = machine_.firstGate; node < nodes_; ++node) {
    const uint32_t c = classOfGate[node];
    if (c != kNone) {
      image_[node] = invertIf(image_[relation_[c].leader], phase(node) != phase(relation_[c].leader));
      continue;
    }
    image_[node] = place(node, merged_.same(logic_, node, now(logic_.left(node)), now(logic_.right(node))));
  }
  for (const uint32_t node : relationCone_) {
    image_[laterItem_[node]] =
        place(laterItem_[node],
              merged_.same(logic_, node, later(logic_.left(node)), later(logic_.right(node))));
  }
  // The next value of every member is asked against that of the first one of
  // its class, with the conflicts of the sweep. What that leaves undecided
  // gets the higher limit (Mishchenko et al., ICCAD 2006, section 4: limits
  // that grow from one pass to the next), and only in a round that has split
  // no class: after a split the round is run again anyway. A member that
  // stays undecided leaves its class (Baumgartner et al., ICCD 2006, section
  // IV: a proof that stays inconclusive refines the candidates like a failed
  // one).
  std::vector<std::pair<uint32_t, uint32_t>> hard;
  // A member whose next value differs from that of its class leaves the
  // class, also where the state of the answer has not split it off: what
  // stays in a class at the fixed point was proved equal.
  const auto refute = [&](uint32_t node, uint32_t leader) {
    if (partition_->leaderOf(node) == partition_->leaderOf(leader)) {
      partition_->remove(node);
    }
  };
  for (uint32_t c = 0; c < relation_.size(); ++c) {
    const auto& entry = relation_[c];
    const Edge first = invertIf(later(edgeOf(entry.leader)), phase(entry.leader));
    for (const auto* members : {&entry.registers, &entry.gates}) {
      for (const uint32_t node : *members) {
        // A member a state has split off already is not asked.
        if (partition_->leaderOf(node) != partition_->leaderOf(entry.leader)) continue;
        const Edge edge = invertIf(later(edgeOf(node)), phase(node));
        if (edge == first) continue;
        if (hard_.contains(pairOf(node, entry.leader))) {
          hard.emplace_back(c, node);
          continue;
        }
        const Answer answer = ask(first, edge, limits_.sweepConflicts);
        if (answer == Answer::Unknown) {
          hard_.insert(pairOf(node, entry.leader));
          hard.emplace_back(c, node);
        } else if (answer == Answer::Different) {
          refute(node, entry.leader);
        }
      }
    }
  }
  size_t hardAsked = 0;
  bool refuted = partition_->changes() != changesBefore;
  for (const auto& [c, node] : hard) {
    if (refuted) break;
    const auto& entry = relation_[c];
    ++hardAsked;
    const Edge first = invertIf(later(edgeOf(entry.leader)), phase(entry.leader));
    const Edge edge = invertIf(later(edgeOf(node)), phase(node));
    const Answer answer = ask(first, edge, limits_.checkConflicts);
    if (answer == Answer::Unknown) partition_->remove(node);
    refuted = answer == Answer::Different;
    if (refuted) refute(node, entry.leader);
  }
  return partition_->changes() == changesBefore && hardAsked == hard.size() &&
         selectRelation() == relation_;
}

// Whether a start state satisfies the relation. The registers known at boot
// have their values in it and the solver gives the others; the relation and
// the codes are then evaluated on that one state (Moon, Bjesse and Pixley, "A
// compositional approach to the combination of combinational and sequential
// equivalence checking of circuits without known reset states", DATE 2007,
// section 4: one pair of states that respects the mapping is written down).
// What does not hold in it leaves the relation, and the rounds go on.
Prover::Start Prover::startHolds() {
  ++epoch_;
  stamp_.resize(merged_.size(), 0);
  side_.resize(merged_.size(), 0);
  literal_.resize(merged_.size(), 0);
  std::unordered_map<Edge, uint32_t> known;
  const size_t changesBefore = partition_->changes();
  const auto changed = [&]() { return partition_->changes() != changesBefore; };
  for (uint32_t node = 1; node < machine_.firstInput(); ++node) {
    const uint8_t start = machine_.registers[node - 1].start;
    if (start == kUnknown) continue;
    const Edge edge = invertIf(image_[node], start == 0);
    if (edge == kFalse || known.contains(edge ^ 1u)) {
      partition_->remove(node);
    } else if (edge != kTrue) {
      known.emplace(edge, node);
    }
  }
  if (changed()) return Start::Changed;
  QuerySolver solver(solverType_);
  std::vector<uint32_t> stack;
  for (uint32_t leaf = 1; leaf < leafNode_.size(); ++leaf) {
    if (machine_.isRegister(leafNode_[leaf])) stack.push_back(leaf);
  }
  close(solver, stack);
  std::vector<int> assumptions;
  std::unordered_map<int, uint32_t> nodeOfLiteral;
  for (const auto& [edge, node] : known) {
    assumptions.push_back(literalOf(solver, edge));
    nodeOfLiteral.emplace(assumptions.back(), node);
  }
  const auto status = solver.solveWithAssumptionsStatus(assumptions, 1000000, 100000000, kNoTickLimit);
  if (status == SATSolverWrapper::SolveStatus::Unknown) return Start::Open;
  if (status == SATSolverWrapper::SolveStatus::Unsat) {
    for (const int literal : solver.failedAssumptions()) {
      partition_->remove(nodeOfLiteral.at(literal));
    }
    return changed() ? Start::Changed : Start::Open;
  }
  // The state, and what the relation says, evaluated on it.
  const auto valueOf = [&](uint32_t node) {
    const Edge edge = image_[node];
    const bool value = nodeOf(edge) != 0 && solver.getLiteralValue(literal_[nodeOf(edge)]);
    return value != isInverted(edge);
  };
  chosenStartBits_ = 0;
  for (uint32_t node = 1; node < machine_.firstInput(); ++node) {
    const bool value = valueOf(node);
    state_[node - 1] = value ? kAllPatterns : 0;
    const uint8_t start = machine_.registers[node - 1].start;
    if (start == kUnknown) {
      ++chosenStartBits_;
    } else if (value != (start == 1)) {
      return Start::Open;
    }
  }
  coneValues_.resize(nodes_);
  const auto read = [&](Edge edge) {
    const uint32_t node = nodeOf(edge);
    const uint64_t word = node == 0 ? 0 : machine_.isRegister(node) ? state_[node - 1] : coneValues_[node];
    return word ^ (isInverted(edge) ? kAllPatterns : 0);
  };
  for (const uint32_t node : relationCone_) {
    const uint64_t a = read(logic_.left(node)), b = read(logic_.right(node));
    coneValues_[node] = logic_.isDifference(node) ? a ^ b : a & b;
  }
  for (const auto& entry : relation_) {
    const uint64_t word = (entry.leader == 0 ? 0 : state_[entry.leader - 1]) ^
                          (phase(entry.leader) ? kAllPatterns : 0);
    for (const uint32_t node : entry.registers) {
      if (((word ^ state_[node - 1] ^ (phase(node) ? kAllPatterns : 0)) & 1u) != 0) partition_->remove(node);
    }
    for (const uint32_t node : entry.gates) {
      if (((word ^ coneValues_[node] ^ (phase(node) ? kAllPatterns : 0)) & 1u) != 0) partition_->remove(node);
    }
  }
  if (changed()) return Start::Changed;
  for (const auto& group : machine_.coded) {
    if ((heldIn(group) & 1u) == 0) return Start::Open;
  }
  return Start::Holds;
}

// The relation is a fixed point when the whole of equation 5 of van Eijk (TCAD
// 2000), applied to it once more, gives it back (his theorem 2). A round that
// took answers of the round before does not show that, so the same relation is
// asked again in full.
bool Prover::prove() {
  chooseStart();
  bool reuse = true;
  for (size_t round = 0; round < limits_.rounds; ++round) {
    const bool holds = this->round(reuse);
    reuse = !holds || !tookAnswer_;
    if (!holds) continue;
    if (!reuse) {
      ++fullRounds_;
      continue;
    }
    const Start start = startHolds();
    if (start == Start::Holds) return true;
    if (start == Start::Open) return false;
  }
  return false;
}

bool Prover::provesOutput(size_t output) {
  for (const auto& [a, b] : machine_.outputs[output]) {
    const Edge x = now(a), y = now(b);
    if (x != y && ask(x, y, limits_.outputConflicts) != Answer::Equal) return false;
  }
  return true;
}

}  // namespace

StateSignalResult proveStateSignalCorrespondence(
    const KInductionProblem& problem,
    const StateSignalInput& input,
    Config::SolverType solverType,
    const StateSignalLimits& limits) {
  StateSignalResult result;
  result.provedOutputs.assign(problem.observedOutputExprs0.size(), false);
  Machine machine;
  if (!buildMachine(problem, input, limits.nodes, machine)) return result;
  result.registers = machine.registers.size();
  findHeldCodes(machine, solverType, limits);
  findHeldOnes(machine, solverType, limits);
  result.heldOneBits = static_cast<size_t>(std::count(machine.heldOnes.begin(), machine.heldOnes.end(), 1));
  Prover prover(machine, solverType, limits);
  result.completed = prover.prove();
  result.rounds = prover.rounds();
  result.fullRounds = prover.fullRounds();
  if (!result.completed) return result;
  result.chosenStartBits = prover.chosenStartBits();
  for (size_t i = 0; i < machine.outputs.size(); ++i) {
    result.provedOutputs[i] = !machine.outputs[i].empty() && prover.provesOutput(i);
  }
  return result;
}

}  // namespace KEPLER_FORMAL::SEC
