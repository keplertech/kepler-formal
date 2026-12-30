// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "property/PropertyWaveform.h"

#include <algorithm>
#include <cctype>
#include <functional>
#include <map>
#include <optional>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "SNLBusTerm.h"
#include "SNLDesign.h"
#include "SNLScalarTerm.h"

namespace KEPLER_FORMAL::SEC {

namespace {

// Half a clock period. A clock starts low and rises in the middle of each
// period.
constexpr size_t kHalfPeriod = 5;

// The values of the sampled signals: one text per signal, with one character
// per step, '0', '1' or 'x' for a value that is not known.
using Samples = std::vector<std::string>;

// Values of formulas in one step, in three values: '0', '1' and 'x' for a
// value that is not known. A shared subformula is computed once.
class StepValues {
 public:
  explicit StepValues(const std::unordered_map<size_t, char>& variables)
      : variables_(variables) {}

  char of(BoolExpr* root) {
    std::vector<BoolExpr*> pending{root};
    while (!pending.empty()) {
      BoolExpr* node = pending.back();
      if (known_.find(node) != known_.end()) {
        pending.pop_back();
        continue;
      }
      char value = '0';
      if (node->getOp() == Op::VAR) {
        // Variable 1 is the constant true and variable 0 the constant false.
        // Any other variable outside the model is a free input: 0, like the
        // free inputs of a trace.
        const auto variable = variables_.find(node->getId());
        value = node->getId() == 1               ? '1'
                : variable != variables_.end() ? variable->second
                                               : '0';
      } else {
        const auto left = known_.find(node->getLeft());
        if (left == known_.end()) {
          pending.push_back(node->getLeft());
          continue;
        }
        const char a = left->second;
        if (node->getOp() == Op::NOT) {
          value = a == 'x' ? 'x' : a == '1' ? '0' : '1';
        } else {
          const auto right = known_.find(node->getRight());
          if (right == known_.end()) {
            pending.push_back(node->getRight());
            continue;
          }
          const char b = right->second;
          // A value that settles the result makes it known whatever the
          // other one is.
          if (node->getOp() == Op::AND) {
            value = a == '0' || b == '0'   ? '0'
                    : a == '1' && b == '1' ? '1'
                                           : 'x';
          } else if (node->getOp() == Op::OR) {
            value = a == '1' || b == '1'   ? '1'
                    : a == '0' && b == '0' ? '0'
                                           : 'x';
          } else {
            value = a == 'x' || b == 'x' ? 'x' : a != b ? '1' : '0';
          }
        }
      }
      known_.emplace(node, value);
      pending.pop_back();
    }
    return known_.at(root);
  }

 private:
  const std::unordered_map<size_t, char>& variables_;
  std::unordered_map<const BoolExpr*, char> known_;
};

// A name as one token of the file: no white space.
std::string token(std::string text) {
  std::replace_if(
      text.begin(), text.end(),
      [](unsigned char character) { return std::isspace(character) != 0; },
      '_');
  return text;
}

// Identifier code of a variable: printable characters, shortest first.
std::string identifierCode(size_t index) {
  std::string code;
  do {
    code += static_cast<char>('!' + index % 94);
    index /= 94;
  } while (index != 0);
  return code;
}

struct Variable {
  // Sampled signals behind the bits, most significant first. None: a clock.
  std::vector<size_t> rows;
  std::string code;
  // A clock that rises only in the steps where its sampled signal is 1.
  bool edge = false;
  // Such a clock that has the level of its sampled signal instead, and this
  // level before the first step.
  std::optional<bool> level;
};

struct Scope {
  // The bits of one signal as (bit index, sampled signal). A scalar and a
  // clock have one bit.
  struct Group {
    std::string name;
    bool indexed = false;
    bool clock = false;
    std::vector<std::pair<size_t, size_t>> bits;
    bool edge = false;
    std::optional<bool> level;
  };
  std::vector<Group> groups;
  std::unordered_map<std::string, size_t> groupByName;
  std::map<std::string, Scope> scopes;
};

// Files the signal under its scopes: "u_core.count[2]" is bit 2 of `count`
// in the scope `u_core`. A name that is already there is ignored.
void addSignal(Scope& root,
               const std::string& name,
               bool clock,
               size_t row,
               bool edge = false,
               std::optional<bool> level = std::nullopt) {
  size_t end = name.size();
  bool indexed = false;
  size_t bit = 0;
  if (const auto open = name.rfind('[');
      !clock && !edge && open != std::string::npos && name.back() == ']' &&
      open + 2 < name.size() && name.size() - open < 12 &&
      std::all_of(name.begin() + static_cast<std::ptrdiff_t>(open) + 1,
                  name.end() - 1, [](unsigned char character) {
                    return std::isdigit(character) != 0;
                  })) {
    indexed = true;
    bit = std::stoul(name.substr(open + 1, name.size() - open - 2));
    end = open;
  }
  Scope* scope = &root;
  size_t begin = 0;
  for (size_t dot = name.find('.'); dot < end; dot = name.find('.', begin)) {
    scope = &scope->scopes[token(name.substr(begin, dot - begin))];
    begin = dot + 1;
  }
  const std::string base = token(name.substr(begin, end - begin));
  // A vector and a scalar of the same name stay apart.
  const auto [group, added] = scope->groupByName.emplace(
      indexed ? base + "[" : base, scope->groups.size());
  if (added) {
    scope->groups.push_back({base, indexed, clock, {}, edge, level});
  }
  auto& bits = scope->groups[group->second].bits;
  if (std::none_of(bits.begin(), bits.end(),
                   [&](const auto& entry) { return entry.first == bit; })) {
    bits.emplace_back(bit, row);
  }
}

// Writes the declarations of a scope and lists its variables.
void declare(const Scope& scope,
             std::ostream& out,
             std::vector<Variable>& variables) {
  for (const auto& group : scope.groups) {
    auto bits = group.bits;
    std::sort(bits.begin(), bits.end(), std::greater<>());
    // One variable per run of consecutive bits, most significant first.
    for (size_t first = 0; first < bits.size();) {
      size_t last = first;
      while (last + 1 < bits.size() &&
             bits[last + 1].first + 1 == bits[last].first) {
        ++last;
      }
      Variable variable;
      variable.code = identifierCode(variables.size());
      variable.edge = group.edge;
      variable.level = group.level;
      out << "$var wire " << last - first + 1 << " " << variable.code << " "
          << group.name;
      if (group.indexed) {
        out << " [" << bits[first].first;
        if (last != first) {
          out << ":" << bits[last].first;
        }
        out << "]";
      }
      out << " $end\n";
      for (size_t i = first; i <= last && !group.clock; ++i) {
        variable.rows.push_back(bits[i].second);
      }
      variables.push_back(std::move(variable));
      first = last + 1;
    }
  }
  for (const auto& [name, inner] : scope.scopes) {
    out << "$scope module " << name << " $end\n";
    declare(inner, out, variables);
    out << "$upscope $end\n";
  }
}

// A name a source design can have as it is written here: identifiers joined
// by dots, with constant indexes.
bool isSourceName(const std::string& name) {
  bool start = true;
  for (const char character : name) {
    const auto letter = static_cast<unsigned char>(character);
    if (start ? std::isalpha(letter) == 0 && character != '_'
              : std::isalnum(letter) == 0 &&
                    std::string_view("_$.[]").find(character) ==
                        std::string_view::npos) {
      return false;
    }
    start = character == '.';
  }
  return !start;
}

// A part of the source design a testbench writes or reads at once: an input
// port, a register, or some bits of one.
struct Piece {
  // "dut.u_core.count", "dut.flags[3:2]" or, for a port, its name.
  std::string target;
  // Written and read as a stream of bits, which is right whether the source
  // declares one vector or an array of words.
  bool stream = false;
  // Sampled signals behind the bits, first bit of the value first. A bit
  // without one is 0.
  std::vector<std::optional<size_t>> rows;

  // The value in a step as a literal. A bit that is not known reads 0.
  std::string value(const Samples& samples, size_t step) const {
    std::string text = std::to_string(rows.size()) + "'b";
    for (const auto& row : rows) {
      text += row.has_value() && samples[*row][step] == '1' ? '1' : '0';
    }
    return text;
  }

  // Number of bits whose value is not known in a step.
  size_t unknown(const Samples& samples, size_t step) const {
    return static_cast<size_t>(
        std::count_if(rows.begin(), rows.end(), [&](const auto& row) {
          return row.has_value() && samples[*row][step] == 'x';
        }));
  }

  // The bits whose value is known in a step, as a literal with a 1 for each.
  std::string known(const Samples& samples, size_t step) const {
    std::string text = std::to_string(rows.size()) + "'b";
    for (const auto& row : rows) {
      text += row.has_value() && samples[*row][step] == 'x' ? '0' : '1';
    }
    return text;
  }
};

// Lists the registers of a scope as pieces. `array` names the array of the
// source when the scope is a memory: its words are the words of that array.
void listRegisters(const Scope& scope,
                   const std::string& path,
                   const std::string& array,
                   const std::vector<WaveformSignal>& signals,
                   std::vector<Piece>& pieces,
                   size_t& unnamed) {
  constexpr std::string_view kWord = "__MEM_CELL";
  for (const auto& group : scope.groups) {
    const bool word = !array.empty() && group.name.size() > kWord.size() &&
                      group.name.compare(0, kWord.size(), kWord) == 0 &&
                      group.name[kWord.size()] == '[';
    const std::string target =
        word ? array + group.name.substr(kWord.size()) : path + "." + group.name;
    if (!isSourceName(target)) {
      unnamed += group.bits.size();
      continue;
    }
    auto bits = group.bits;
    std::sort(bits.begin(), bits.end(), std::greater<>());
    if (!group.indexed) {
      pieces.push_back({target, false, {bits.front().second}});
      continue;
    }
    const auto& range = signals[bits.front().second].range;
    const bool upward = range.has_value() && range->first < range->second;
    const auto rowsOf = [&](size_t first, size_t last) {
      std::vector<std::optional<size_t>> rows;
      for (size_t i = first; i <= last; ++i) {
        rows.emplace_back(bits[i].second);
      }
      if (upward) {
        std::reverse(rows.begin(), rows.end());
      }
      return rows;
    };
    // Every bit the source declares is known: the vector as a whole.
    if (range.has_value() &&
        static_cast<long>(bits.front().first) ==
            std::max(range->first, range->second) &&
        static_cast<long>(bits.back().first) ==
            std::min(range->first, range->second) &&
        bits.size() == bits.front().first - bits.back().first + 1) {
      pieces.push_back({target, true, rowsOf(0, bits.size() - 1)});
      continue;
    }
    // Otherwise one piece per run of consecutive bits.
    for (size_t first = 0; first < bits.size();) {
      size_t last = first;
      while (last + 1 < bits.size() &&
             bits[last + 1].first + 1 == bits[last].first) {
        ++last;
      }
      const std::string high = std::to_string(bits[first].first);
      const std::string low = std::to_string(bits[last].first);
      // A word of a memory known from bit 0 up is the word itself.
      const bool whole = word && bits[last].first == 0 && last + 1 == bits.size() &&
                         first == 0;
      pieces.push_back({whole ? target
                              : target + "[" +
                                    (first == last ? high
                                     : upward      ? low + ":" + high
                                                   : high + ":" + low) +
                                    "]",
                        false, rowsOf(first, last)});
      first = last + 1;
    }
  }
  constexpr std::string_view kMemory = "_mem";
  for (const auto& [name, inner] : scope.scopes) {
    const bool memory =
        name.size() > kMemory.size() &&
        name.compare(name.size() - kMemory.size(), kMemory.size(), kMemory) == 0;
    listRegisters(inner, path + "." + name,
                  memory ? path + "." +
                               name.substr(0, name.size() - kMemory.size())
                         : std::string(),
                  signals, pieces, unnamed);
  }
}

// A design a testbench instantiates: the name of its instance, its top
// module, and its signals as a range of the signals of the waveform.
struct Replayed {
  std::string instance;
  std::string top;
  size_t first = 0;
  size_t last = 0;
};

// The testbench of a replayed trace, from the values sampled in each step.
std::string writeTestbench(const std::vector<std::string>& comment,
                           const std::vector<Replayed>& designs,
                           const std::vector<WaveformSignal>& signals,
                           const Samples& samples,
                           size_t steps,
                           bool fallingEdge = false) {
  for (const auto& design : designs) {
    if (!isSourceName(design.top) ||
        design.top.find_first_of(".[") != std::string::npos) {
      return {};
    }
  }
  const bool pair = designs.size() > 1;
  struct Side {
    Scope inputs;
    Scope registers;
    Scope outputs;
    Scope free;
    std::string connections;
  };
  std::vector<Side> sides(designs.size());
  // A port that carries the clock of one design runs for all of them.
  std::unordered_set<std::string> clocks;
  std::unordered_set<std::string> edges;
  // Those of them whose levels the trace chooses, with the first level.
  std::unordered_map<std::string, bool> levels;
  for (size_t d = 0; d < designs.size(); ++d) {
    for (size_t i = designs[d].first; i < designs[d].last; ++i) {
      const auto& signal = signals[i];
      if (signal.name.empty()) {
        continue;
      }
      if (signal.role == WaveformSignal::Role::Input) {
        addSignal(sides[d].inputs, signal.name, signal.clock, i, signal.edge,
                  signal.level);
        if (signal.clock) {
          clocks.insert(token(signal.name));
        }
        if (signal.edge) {
          edges.insert(token(signal.name));
        }
        if (signal.level.has_value()) {
          levels.emplace(token(signal.name), *signal.level);
        }
      } else if (signal.role == WaveformSignal::Role::Register) {
        addSignal(sides[d].registers, signal.name, false, i);
      } else if (signal.role == WaveformSignal::Role::Output) {
        addSignal(sides[d].outputs, signal.name, false, i);
      } else if (signal.role == WaveformSignal::Role::Free) {
        addSignal(sides[d].free, signal.name, false, i);
      }
    }
  }

  std::ostringstream out;
  out << "// Written by kepler-formal.\n";
  for (const auto& line : comment) {
    out << "// " << line << "\n";
  }
  out << "//\n"
      << (pair ? "// Replays the trace on the two source designs: drives the "
                 "inputs step by step,\n"
                 "// starts the registers at the first values the trace knows "
                 "and records every\n"
                 "// signal in replay.vcd. It then tells whether the "
                 "registers and the compared\n"
                 "// outputs end as in the trace.\n"
               : "// Replays the trace on the source design: drives the "
                 "inputs step by step,\n"
                 "// starts the registers at their first values and records "
                 "every signal in\n"
                 "// replay.vcd. It then tells whether the registers end as "
                 "in the trace.\n")
      << "`timescale 1ns/1ns\nmodule kepler_formal_replay;\n";
  // The input ports, as the top design declares them. The designs of a pair
  // share the ports of the same name.
  std::vector<Piece> ports;
  // The ports of clocks given by their level in each step.
  std::vector<Piece> clockPorts;
  // The clocks whose edges the trace chooses.
  std::vector<Piece> edgeClocks;
  // The clocks whose levels the trace chooses, with the first level.
  std::vector<std::pair<Piece, bool>> levelClocks;
  std::unordered_map<std::string, std::string> declared;
  for (auto& side : sides) {
    for (const auto& group : side.inputs.groups) {
      if (!isSourceName(group.name) ||
          group.name.find('[') != std::string::npos) {
        continue;
      }
      side.connections += std::string(side.connections.empty() ? "" : ", ") +
                          "." + group.name + "(" + group.name + ")";
      std::ostringstream declaration;
      Piece port{group.name, false, {}};
      if (clocks.find(group.name) != clocks.end()) {
        declaration << "  logic " << group.name << " = 1'b0;\n  always #"
                    << kHalfPeriod << " " << group.name << " = ~"
                    << group.name << ";\n";
      } else if (edges.find(group.name) != edges.end()) {
        const auto level = levels.find(group.name);
        declaration << "  logic " << group.name << " = 1'b"
                    << (level != levels.end() && level->second ? 1 : 0)
                    << ";\n";
        port.rows.emplace_back(group.bits.front().second);
      } else if (!group.indexed) {
        declaration << "  logic " << group.name << ";\n";
        port.rows.emplace_back(group.bits.front().second);
      } else {
        const auto [low, high] = std::minmax_element(
            group.bits.begin(), group.bits.end());
        const auto range =
            signals[group.bits.front().second].range.value_or(
                std::make_pair(static_cast<int>(high->first),
                               static_cast<int>(low->first)));
        declaration << "  logic [" << range.first << ":" << range.second
                    << "] " << group.name << ";\n";
        for (int bit = range.first;;
             bit += range.first < range.second ? 1 : -1) {
          const auto known = std::find_if(
              group.bits.begin(), group.bits.end(), [&](const auto& entry) {
                return static_cast<long>(entry.first) == bit;
              });
          port.rows.push_back(known != group.bits.end()
                                  ? std::optional<size_t>(known->second)
                                  : std::nullopt);
          if (bit == range.second) {
            break;
          }
        }
      }
      const auto [same, added] =
          declared.emplace(group.name, declaration.str());
      if (!added) {
        if (same->second != declaration.str()) {
          // The two designs declare the port differently.
          return {};
        }
        continue;
      }
      out << declaration.str();
      if (const auto first = levels.find(group.name);
          !port.rows.empty() && first != levels.end()) {
        levelClocks.emplace_back(std::move(port), first->second);
      } else if (!port.rows.empty()) {
        const bool level = std::all_of(
            port.rows.begin(), port.rows.end(),
            [&](const std::optional<size_t>& row) {
              return row.has_value() && signals[*row].clockLevel;
            });
        (level ? clockPorts
               : edges.find(group.name) != edges.end() ? edgeClocks : ports)
            .push_back(std::move(port));
      }
    }
  }
  std::vector<Piece> state;
  std::vector<Piece> outputs;
  std::vector<Piece> free;
  size_t unnamed = 0;
  for (size_t d = 0; d < designs.size(); ++d) {
    size_t ignored = 0;
    listRegisters(sides[d].registers, designs[d].instance, {}, signals, state,
                  unnamed);
    listRegisters(sides[d].outputs, designs[d].instance, {}, signals, outputs,
                  ignored);
    listRegisters(sides[d].free, designs[d].instance, {}, signals, free,
                  ignored);
    out << "  " << designs[d].top << " " << designs[d].instance << "("
        << sides[d].connections << ");\n";
  }

  out << "  int differences = 0;\n"
         "  task differs(input string name);\n"
         "    differences++;\n"
         "    $display(\"kepler-formal replay: %s differs from the trace.\", "
         "name);\n"
         "  endtask\n"
         "  initial begin\n"
         "    $dumpfile(\"replay.vcd\");\n"
         "    $dumpvars(0, kepler_formal_replay);\n";
  size_t now = 0;
  const auto waitUntil = [&](size_t time) {
    if (time != now) {
      out << "    #" << time - now << ";\n";
      now = time;
    }
  };
  // A clock whose edges the trace chooses rises in the middle of the steps
  // that have its edge and falls where the next step begins.
  // A clock whose levels the trace chooses moves there too, to the level of
  // the step.
  const auto setEdgeClocks = [&](size_t step, const char* level) {
    for (const auto& clock : edgeClocks) {
      if (clock.value(samples, step) == "1'b1") {
        if (level[0] == '1') {
          waitUntil(waveformSampleTime(step));
        }
        out << "    " << clock.target << " = 1'b" << level << ";\n";
      }
    }
    for (const auto& [clock, first] : levelClocks) {
      const std::string before =
          step == 0 ? (first ? "1'b1" : "1'b0") : clock.value(samples, step - 1);
      if (level[0] == '1' && clock.value(samples, step) != before) {
        waitUntil(waveformSampleTime(step));
        out << "    " << clock.target << " = " << clock.value(samples, step)
            << ";\n";
      }
    }
  };
  for (size_t step = 0; step < steps; ++step) {
    out << "    // Step " << step << ".\n";
    if (clockPorts.empty()) {
      // A step begins where the clock falls. What is sampled on that edge
      // belongs to the step before, so the inputs change after it.
      waitUntil(2 * kHalfPeriod * step + (fallingEdge && step != 0 ? 1 : 0));
      if (step != 0) {
        setEdgeClocks(step - 1, "0");
      }
    } else {
      // With several clocks a step begins where they change, as in the
      // waveform of the trace. Their edges sample the inputs of the step
      // before, so the inputs change after them.
      const size_t begin = step == 0 ? 0 : waveformSampleTime(step - 1);
      waitUntil(begin);
      for (const auto& port : clockPorts) {
        if (const auto value = port.value(samples, step);
            step == 0 || value != port.value(samples, step - 1)) {
          out << "    " << port.target << " = " << value << ";\n";
        }
      }
      waitUntil(begin + 1);
    }
    for (const auto& port : ports) {
      if (const auto value = port.value(samples, step);
          step == 0 || value != port.value(samples, step - 1)) {
        out << "    " << port.target << " = " << value << ";\n";
      }
    }
    // A signal that nothing drives in the design is held by its path.
    for (const auto& piece : free) {
      if (const auto value = piece.value(samples, step);
          step == 0 || value != piece.value(samples, step - 1)) {
        out << "    force " << piece.target << " = " << value << ";\n";
      }
    }
    if (step == 0) {
      // After the design has run its own initial statements.
      waitUntil(1);
      if (unnamed != 0) {
        out << "    // " << unnamed
            << " register bit(s) have no name in the source: they start as "
               "the simulator leaves them.\n";
      }
      for (const auto& piece : state) {
        // A register the trace knows no first value of starts as the
        // simulator leaves it too.
        if (piece.unknown(samples, 0) == piece.rows.size()) {
          continue;
        }
        out << "    " << (piece.stream ? "{>>{" + piece.target + "}}"
                                       : piece.target)
            << " = " << piece.value(samples, 0) << ";\n";
      }
    }
    if (step + 1 != steps) {
      setEdgeClocks(step, "1");
    }
  }
  out << "    // The last step, before the rising edge that samples it.\n";
  waitUntil(waveformSampleTime(steps - 1) - 1);
  for (const auto* pieces : {&state, &outputs}) {
    for (const auto& piece : *pieces) {
      // The bits the trace does not know are left out of the comparison.
      const size_t unknown = piece.unknown(samples, steps - 1);
      if (unknown == piece.rows.size()) {
        continue;
      }
      const std::string seen = piece.stream ? "seen" : piece.target;
      const std::string compared =
          (unknown == 0
               ? seen
               : "(" + seen + " & " + piece.known(samples, steps - 1) + ")") +
          " !== " + piece.value(samples, steps - 1);
      if (piece.stream) {
        out << "    begin logic [" << piece.rows.size() - 1
            << ":0] seen; seen = {>>{" << piece.target << "}}; if ("
            << compared << ") differs(\"" << piece.target << "\"); end\n";
      } else {
        out << "    if (" << compared << ") differs(\"" << piece.target
            << "\");\n";
      }
    }
  }
  out << "    if (differences == 0) $display(\"kepler-formal replay: the "
         "simulation follows the trace.\");\n"
         "    else $display(\"kepler-formal replay: the simulation does not "
         "follow the trace.\");\n";
  if (clockPorts.empty()) {
    setEdgeClocks(steps - 1, "1");
    // What is sampled on the falling edge that ends the last step is
    // evaluated at that edge: the simulation runs past it.
    waitUntil(2 * kHalfPeriod * steps + (fallingEdge ? 1 : 0));
  } else {
    // The clock edges that sample the last step, and a moment after them.
    waitUntil(waveformSampleTime(steps - 1));
    out << "    // The clock edges that sample the last step.\n";
    for (const auto& port : clockPorts) {
      if (const auto value = port.value(samples, steps);
          value != port.value(samples, steps - 1)) {
        out << "    " << port.target << " = " << value << ";\n";
      }
    }
    waitUntil(waveformSampleTime(steps - 1) + 1);
  }
  out << "    $finish;\n  end\nendmodule\n";
  if (pair) {
    out << "\n// Each design is compiled into a library of its own, so the "
           "two may use the\n// same module names.\n"
           "config kepler_formal_replay_pair;\n"
           "  design kepler_formal_replay;\n";
    for (const auto& design : designs) {
      out << "  instance kepler_formal_replay." << design.instance
          << " liblist " << design.instance << ";\n";
    }
    out << "endconfig\n";
  }
  return out.str();
}

// The text of a value change dump: the declarations of `root`, under the
// scope `top` when one is named, then the values of every step.
std::string writeVcd(const std::vector<std::string>& comment,
                     const std::string& top,
                     const Scope& root,
                     bool anyClock,
                     const Samples& samples,
                     size_t steps) {
  // A row with a value after the last step: the level of one of several
  // clocks.
  bool levels = false;
  for (const auto& row : samples) {
    levels = levels || row.size() > steps;
  }
  std::ostringstream out;
  out << "$version kepler-formal $end\n$comment\n";
  for (const auto& line : comment) {
    out << "  " << line << "\n";
  }
  if (levels) {
    out << "  One step lasts " << 2 * kHalfPeriod
        << " ns and ends where any clock changes. A clock edge samples the "
           "values shown before it.\n"
        << "  The edges at " << waveformSampleTime(steps - 1)
        << " ns sample the last step.\n";
  } else {
    out << "  One clock period is one step. A rising clock edge samples the "
           "values shown before it.\n"
        << "  The rising edge at " << waveformSampleTime(steps - 1)
        << " ns samples the last step.\n";
  }
  out << "$end\n$timescale 1ns $end\n";
  if (!top.empty()) {
    out << "$scope module " << top << " $end\n";
  }
  std::vector<Variable> variables;
  declare(root, out, variables);
  if (!top.empty()) {
    out << "$upscope $end\n";
  }
  out << "$enddefinitions $end\n";

  const auto bitsOf = [&](const Variable& variable, size_t step) {
    std::string bits;
    for (const size_t row : variable.rows) {
      bits += samples[row][step];
    }
    return bits;
  };
  const auto write = [&](const Variable& variable, const std::string& bits) {
    if (bits.size() == 1) {
      out << bits << variable.code << "\n";
    } else {
      out << "b" << bits << " " << variable.code << "\n";
    }
  };
  // A clock whose edges the trace chooses moves only in the steps that have
  // its edge; its value at time 0 is written with the data.
  const auto writeClocks = [&](char level, std::optional<size_t> step) {
    for (const auto& variable : variables) {
      if (variable.rows.empty() ||
          (variable.edge && !variable.level.has_value() && step.has_value() &&
           samples[variable.rows.front()][*step] == '1')) {
        out << level << variable.code << "\n";
      } else if (variable.level.has_value() && level == '1' &&
                 step.has_value()) {
        // A clock whose levels the trace chooses takes the level of the step.
        const auto& row = samples[variable.rows.front()];
        if (row[*step] !=
            (*step == 0 ? (*variable.level ? '1' : '0') : row[*step - 1])) {
          out << row[*step] << variable.code << "\n";
        }
      }
    }
  };
  out << "#0\n$dumpvars\n";
  writeClocks('0', std::nullopt);
  for (const auto& variable : variables) {
    if (variable.edge) {
      write(variable, variable.level.value_or(false) ? "1" : "0");
    } else if (!variable.rows.empty()) {
      write(variable, bitsOf(variable, 0));
    }
  }
  out << "$end\n";
  for (size_t step = 0; step < steps; ++step) {
    // The rising edge that samples this step: the registers and the inputs
    // take the values of the next step there.
    out << "#" << waveformSampleTime(step) << "\n";
    writeClocks('1', step);
    for (const auto& variable : variables) {
      if (variable.rows.empty() || variable.edge ||
          (step + 1 == steps &&
           samples[variable.rows.front()].size() <= steps)) {
        continue;
      }
      if (const auto bits = bitsOf(variable, step + 1);
          bits != bitsOf(variable, step)) {
        write(variable, bits);
      }
    }
    if (anyClock || step + 1 == steps) {
      out << "#" << waveformSampleTime(step) + kHalfPeriod << "\n";
      writeClocks('0', step);
    }
  }
  return out.str();
}

}  // namespace

size_t waveformSampleTime(size_t step) {
  return kHalfPeriod * (2 * step + 1);
}

WaveformSignal portSignal(const naja::NL::SNLDesign* top,
                          std::string name,
                          BoolExpr* value) {
  WaveformSignal signal{std::move(name), value, false};
  if (top == nullptr) {
    return signal;
  }
  if (const size_t size = signal.name.size();
      size > 3 && signal.name.compare(size - 3, 3, "[0]") == 0 &&
      top->getScalarTerm(naja::NL::NLName(
          signal.name.substr(0, size - 3))) != nullptr) {
    signal.name.resize(size - 3);
  } else if (const auto* bus = top->getBusTerm(naja::NL::NLName(
                 signal.name.substr(0, signal.name.rfind('['))))) {
    signal.range = {bus->getMSB(), bus->getLSB()};
  }
  return signal;
}

WaveformSignal registerSignal(const SequentialDesignModel& model,
                              const SignalKey& key,
                              BoolExpr* value) {
  const auto net = model.outputNetNameByKey.find(key);
  const bool named =
      net != model.outputNetNameByKey.end() && !net->second.empty();
  std::string name;
  if (named) {
    name = net->second;
  } else if (const auto shown = model.displayNameByKey.find(key);
             shown != model.displayNameByKey.end()) {
    name = shown->second;
  }
  // A memory cell is named after the path of its instance, which is
  // written with slashes: "u_core/store/.cell".
  for (auto slash = name.find('/'); slash != std::string::npos;
       slash = name.find('/', slash)) {
    name.replace(slash, name.compare(slash, 2, "/.") == 0 ? 2 : 1, ".");
  }
  WaveformSignal signal{std::move(name), value, false};
  signal.role = WaveformSignal::Role::Register;
  if (const auto range = model.outputNetRangeByKey.find(key);
      named && range != model.outputNetRangeByKey.end()) {
    signal.range = range->second;
  }
  return signal;
}

std::string buildVcd(const SequentialDesignModel& model,
                     const KInductionResult::CounterexampleWitness& witness,
                     const WaveformRequest& request,
                     std::string* testbench) {
  // The inputs, by the name the engines report them under.
  std::unordered_map<std::string, size_t> inputByName;
  for (const auto& key : model.environmentInputs) {
    const auto name = model.displayNameByKey.find(key);
    const auto variable = model.inputVarByKey.find(key);
    if (name != model.displayNameByKey.end() &&
        variable != model.inputVarByKey.end()) {
      inputByName.emplace(name->second, variable->second);
    }
  }
  struct StateBit {
    size_t variable = 0;
    BoolExpr* next = nullptr;
  };
  std::vector<StateBit> state;
  std::unordered_map<size_t, char> values;
  for (const auto& key : model.stateBits) {
    const size_t variable = model.inputVarByKey.at(key);
    state.push_back({variable, model.nextStateExprByStateKey.at(key)});
    const auto initial = model.initialStateValueByKey.find(key);
    values[variable] =
        initial != model.initialStateValueByKey.end() && initial->second
            ? '1'
            : '0';
  }

  // The replay: one step per frame of the trace, up to the reported one.
  const size_t steps = witness.badFrame + 1;
  std::vector<const KInductionResult::FrameInputAssignments*> frames(steps,
                                                                    nullptr);
  for (const auto& frame : witness.inputTrace) {
    if (frame.frame < steps) {
      frames[frame.frame] = &frame;
    }
  }
  Samples samples(request.signals.size(), std::string(steps, '0'));
  bool bad = false;
  for (size_t step = 0; step < steps; ++step) {
    // An input the trace does not name is free: 0.
    for (const auto& [name, variable] : inputByName) {
      values[variable] = '0';
    }
    if (frames[step] != nullptr) {
      for (const auto& assignment : frames[step]->assignments) {
        if (const auto input = inputByName.find(assignment.signal);
            input != inputByName.end()) {
          values[input->second] = assignment.value ? '1' : '0';
        }
      }
    }
    StepValues now(values);
    for (size_t i = 0; i < request.signals.size(); ++i) {
      if (!request.signals[i].clock) {
        samples[i][step] = now.of(request.signals[i].value);
      }
    }
    bad = now.of(request.bad) == '1';
    std::string next;
    next.reserve(state.size());
    for (const auto& bit : state) {
      next.push_back(now.of(bit.next));
    }
    for (size_t i = 0; i < state.size(); ++i) {
      values[state[i].variable] = next[i];
    }
  }
  if (!bad) {
    return {};
  }
  // The level of each clock after the last step: its value in the next one.
  for (const auto& [name, variable] : inputByName) {
    values[variable] = '0';
  }
  StepValues after(values);
  for (size_t i = 0; i < request.signals.size(); ++i) {
    if (request.signals[i].clockLevel) {
      samples[i].push_back(after.of(request.signals[i].value));
    }
  }
  if (testbench != nullptr) {
    *testbench = writeTestbench(
        request.comment, {{"dut", request.top, 0, request.signals.size()}},
        request.signals, samples, steps, request.fallingEdge);
  }

  Scope root;
  bool anyClock = false;
  for (size_t i = 0; i < request.signals.size(); ++i) {
    if (request.signals[i].name.empty()) {
      continue;
    }
    addSignal(root, request.signals[i].name, request.signals[i].clock, i,
              request.signals[i].edge);
    anyClock = anyClock || request.signals[i].clock || request.signals[i].edge;
  }
  return writeVcd(request.comment, token(request.top), root, anyClock, samples,
                  steps);
}

std::string buildComparisonVcd(
    const ComparisonWaveformRequest& request,
    const KInductionResult::CounterexampleWitness& witness,
    std::string* testbench) {
  // The steps: the reset cycles of the trace, then its cycles up to the
  // reported one.
  const size_t resetSteps = witness.resetInputTrace.size();
  const size_t steps = resetSteps + witness.badFrame + 1;
  std::vector<const KInductionResult::FrameInputAssignments*> frames(steps,
                                                                    nullptr);
  for (const auto& frame : witness.resetInputTrace) {
    if (frame.frame < resetSteps) {
      frames[frame.frame] = &frame;
    }
  }
  for (const auto& frame : witness.inputTrace) {
    if (frame.frame <= witness.badFrame) {
      frames[resetSteps + frame.frame] = &frame;
    }
  }

  struct StateBit {
    size_t variable = 0;
    BoolExpr* next = nullptr;
  };
  struct Side {
    // The inputs, by the name the engines report them under.
    std::unordered_map<std::string, size_t> inputByName;
    // The reset inputs with the value that holds each of them active.
    std::vector<std::pair<size_t, bool>> resets;
    std::vector<StateBit> state;
    std::unordered_map<size_t, char> values;
    // The compared outputs: reported name and sampled signal.
    std::unordered_map<std::string, size_t> outputByName;
    // The signals of the design are [first, last).
    size_t first = 0;
    size_t last = 0;
    // Every input is a port of the top design: a testbench can drive it.
    bool driven = true;
  };
  const std::unordered_set<std::string> compared(
      request.comparedOutputs.begin(), request.comparedOutputs.end());
  std::array<Side, 2> sides;
  std::vector<WaveformSignal> signals;
  for (size_t d = 0; d < sides.size(); ++d) {
    const auto& model = *request.designs[d].model;
    const auto* top = request.designs[d].top;
    auto& side = sides[d];
    side.first = signals.size();
    side.driven = top != nullptr;
    for (const auto& key : model.environmentInputs) {
      const auto name = model.displayNameByKey.find(key);
      const auto variable = model.inputVarByKey.find(key);
      if (name == model.displayNameByKey.end() ||
          variable == model.inputVarByKey.end()) {
        continue;
      }
      side.inputByName.emplace(name->second, variable->second);
      for (const auto& [port, active] : request.resetPorts) {
        // A scalar port is reported as its bit 0.
        if (name->second == port || name->second == port + "[0]") {
          side.resets.emplace_back(variable->second, active);
        }
      }
      WaveformSignal signal =
          portSignal(top, name->second, BoolExpr::Var(variable->second));
      signal.role = WaveformSignal::Role::Input;
      signal.edge = std::find(model.clockEdgeInputs.begin(),
                              model.clockEdgeInputs.end(),
                              key) != model.clockEdgeInputs.end();
      signal.clock = !signal.edge &&
                     std::find(model.clockCarrierVarIDs.begin(),
                               model.clockCarrierVarIDs.end(),
                               variable->second) !=
                         model.clockCarrierVarIDs.end();
      if (std::find(model.clockLevelInputs.begin(),
                    model.clockLevelInputs.end(),
                    key) != model.clockLevelInputs.end()) {
        const auto first = model.initialStateValueByKey.find(
            SequentialDesignModel::clockLevelStateKey(key));
        signal.level =
            first != model.initialStateValueByKey.end() && first->second;
      }
      side.driven = side.driven &&
                    (signal.range.has_value() ||
                     top->getScalarTerm(naja::NL::NLName(signal.name)) !=
                         nullptr);
      signals.push_back(std::move(signal));
    }
    for (const auto& key : model.stateBits) {
      const auto variable = model.inputVarByKey.find(key);
      const auto next = model.nextStateExprByStateKey.find(key);
      if (variable == model.inputVarByKey.end() ||
          next == model.nextStateExprByStateKey.end() ||
          next->second == nullptr) {
        continue;
      }
      side.state.push_back({variable->second, next->second});
      const auto initial = model.initialStateValueByKey.find(key);
      side.values[variable->second] =
          initial == model.initialStateValueByKey.end() ? 'x'
          : initial->second                             ? '1'
                                                        : '0';
      if (std::any_of(model.clockLevelInputs.begin(),
                      model.clockLevelInputs.end(), [&](const auto& clock) {
                        return SequentialDesignModel::clockLevelStateKey(
                                   clock) == key;
                      })) {
        // The level a clock had in the step before: the clock itself shows it.
        continue;
      }
      signals.push_back(
          registerSignal(model, key, BoolExpr::Var(variable->second)));
    }
    for (const auto& key : model.allObservedOutputs) {
      const auto name = model.displayNameByKey.find(key);
      const auto driven = model.drivenOutputExprByKey.find(key);
      const auto observed = model.observedOutputExprByKey.find(key);
      BoolExpr* value =
          driven != model.drivenOutputExprByKey.end() ? driven->second
          : observed != model.observedOutputExprByKey.end() ? observed->second
                                                            : nullptr;
      if (name == model.displayNameByKey.end() || value == nullptr) {
        continue;
      }
      WaveformSignal signal = portSignal(top, name->second, value);
      if (compared.find(name->second) != compared.end()) {
        signal.role = WaveformSignal::Role::Output;
        side.outputByName.emplace(name->second, signals.size());
      }
      signals.push_back(std::move(signal));
    }
    side.last = signals.size();
  }

  // The replay, in three values: the two designs take the same inputs.
  Samples samples(signals.size(), std::string(steps, '0'));
  for (size_t step = 0; step < steps; ++step) {
    for (auto& side : sides) {
      // An input the trace does not name is free: 0.
      for (const auto& [name, variable] : side.inputByName) {
        side.values[variable] = '0';
      }
      if (frames[step] != nullptr) {
        for (const auto& assignment : frames[step]->assignments) {
          if (const auto input = side.inputByName.find(assignment.signal);
              input != side.inputByName.end()) {
            side.values[input->second] = assignment.value ? '1' : '0';
          }
        }
      }
      if (resetSteps != 0) {
        for (const auto& [variable, active] : side.resets) {
          side.values[variable] = (step < resetSteps) == active ? '1' : '0';
        }
      }
      StepValues now(side.values);
      for (size_t i = side.first; i < side.last; ++i) {
        if (!signals[i].clock) {
          samples[i][step] = now.of(signals[i].value);
        }
      }
      std::string next;
      next.reserve(side.state.size());
      for (const auto& bit : side.state) {
        next.push_back(now.of(bit.next));
      }
      for (size_t i = 0; i < side.state.size(); ++i) {
        side.values[side.state[i].variable] = next[i];
      }
    }
  }

  // The last step has to show the reported difference: every output the
  // trace reports, with the two values it reports.
  const auto last = [&](const Side& side, const std::string& output) {
    const auto row = side.outputByName.find(output);
    return row == side.outputByName.end() ? 'x'
                                          : samples[row->second][steps - 1];
  };
  bool shown = !witness.outputMismatches.empty();
  for (const auto& mismatch : witness.outputMismatches) {
    shown = shown &&
            last(sides[0], mismatch.signal) ==
                (mismatch.design0Value ? '1' : '0') &&
            last(sides[1], mismatch.signal) ==
                (mismatch.design1Value ? '1' : '0');
  }
  if (witness.outputMismatches.empty()) {
    // A trace that names no output: some compared output has to differ.
    for (const auto& output : request.comparedOutputs) {
      const char value0 = last(sides[0], output);
      const char value1 = last(sides[1], output);
      shown = shown || (value0 != 'x' && value1 != 'x' && value0 != value1);
    }
  }
  if (!shown) {
    return {};
  }

  std::vector<std::string> comment;
  comment.push_back("The two designs differ at cycle " +
                    std::to_string(witness.badFrame) +
                    ". design1 is the first design of the run and design2 "
                    "the second.");
  constexpr size_t kListedOutputs = 8;
  for (size_t i = 0;
       i < witness.outputMismatches.size() && i < kListedOutputs; ++i) {
    const auto& mismatch = witness.outputMismatches[i];
    comment.push_back("Output " + mismatch.signal + " is " +
                      (mismatch.design0Value ? "1" : "0") + " in design1 and " +
                      (mismatch.design1Value ? "1" : "0") + " in design2.");
  }
  if (witness.outputMismatches.size() > kListedOutputs) {
    comment.push_back(
        "And " +
        std::to_string(witness.outputMismatches.size() - kListedOutputs) +
        " more output bit(s) differ.");
  }
  if (std::any_of(signals.begin(), signals.end(),
                  [](const auto& signal) { return signal.edge; })) {
    comment.push_back("A step has an edge of some of the clocks, or of none: "
                      "a clock rises only in the steps that have its edge.");
  }
  if (std::any_of(signals.begin(), signals.end(), [](const auto& signal) {
        return signal.level.has_value();
      })) {
    comment.push_back("A clock with registers on its falling edge is shown "
                      "with its levels: it rises or falls where a step is "
                      "sampled.");
  }
  if (resetSteps != 0) {
    comment.push_back("The first " + std::to_string(resetSteps) +
                      " clock period(s) are the reset cycles; cycle 0 "
                      "follows them.");
  }
  if (std::any_of(samples.begin(), samples.end(), [](const auto& row) {
        return row.find('x') != std::string::npos;
      })) {
    comment.push_back("x is a value that is not known: a register starts as "
                      "x when the design gives it no first value.");
  }

  if (testbench != nullptr && sides[0].driven && sides[1].driven) {
    *testbench = writeTestbench(
        comment,
        {{"design1", request.designs[0].top->getName().getString(),
          sides[0].first, sides[0].last},
         {"design2", request.designs[1].top->getName().getString(),
          sides[1].first, sides[1].last}},
        signals, samples, steps);
  }

  Scope root;
  bool anyClock = false;
  for (size_t d = 0; d < sides.size(); ++d) {
    for (size_t i = sides[d].first; i < sides[d].last; ++i) {
      if (signals[i].name.empty()) {
        continue;
      }
      addSignal(root, (d == 0 ? "design1." : "design2.") + signals[i].name,
                signals[i].clock, i, signals[i].edge, signals[i].level);
      anyClock = anyClock || signals[i].clock || signals[i].edge;
    }
  }
  return writeVcd(comment, {}, root, anyClock, samples, steps);
}

}  // namespace KEPLER_FORMAL::SEC
