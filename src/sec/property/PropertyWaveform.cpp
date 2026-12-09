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
#include <utility>

namespace KEPLER_FORMAL::SEC {

namespace {

// Half a clock period. A clock starts low and rises in the middle of each
// period.
constexpr size_t kHalfPeriod = 5;

// Values of formulas in one step. A shared subformula is computed once.
class StepValues {
 public:
  explicit StepValues(const std::unordered_map<size_t, bool>& variables)
      : variables_(variables) {}

  bool of(BoolExpr* root) {
    std::vector<BoolExpr*> pending{root};
    while (!pending.empty()) {
      BoolExpr* node = pending.back();
      if (known_.find(node) != known_.end()) {
        pending.pop_back();
        continue;
      }
      bool value = false;
      if (node->getOp() == Op::VAR) {
        // Variable 1 is the constant true and variable 0 the constant false.
        // Any other variable outside the model is a free input: 0, like the
        // free inputs of a trace.
        const auto variable = variables_.find(node->getId());
        value = node->getId() == 1 ||
                (variable != variables_.end() && variable->second);
      } else {
        const auto left = known_.find(node->getLeft());
        if (left == known_.end()) {
          pending.push_back(node->getLeft());
          continue;
        }
        const bool a = left->second;
        if (node->getOp() == Op::NOT) {
          value = !a;
        } else {
          const auto right = known_.find(node->getRight());
          if (right == known_.end()) {
            pending.push_back(node->getRight());
            continue;
          }
          const bool b = right->second;
          value = node->getOp() == Op::AND   ? (a && b)
                  : node->getOp() == Op::OR ? (a || b)
                                            : (a != b);
        }
      }
      known_.emplace(node, value);
      pending.pop_back();
    }
    return known_.at(root);
  }

 private:
  const std::unordered_map<size_t, bool>& variables_;
  std::unordered_map<const BoolExpr*, bool> known_;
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
};

struct Scope {
  // The bits of one signal as (bit index, sampled signal). A scalar and a
  // clock have one bit.
  struct Group {
    std::string name;
    bool indexed = false;
    bool clock = false;
    std::vector<std::pair<size_t, size_t>> bits;
  };
  std::vector<Group> groups;
  std::unordered_map<std::string, size_t> groupByName;
  std::map<std::string, Scope> scopes;
};

// Files the signal under its scopes: "u_core.count[2]" is bit 2 of `count`
// in the scope `u_core`. A name that is already there is ignored.
void addSignal(Scope& root, const std::string& name, bool clock, size_t row) {
  size_t end = name.size();
  bool indexed = false;
  size_t bit = 0;
  if (const auto open = name.rfind('[');
      !clock && open != std::string::npos && name.back() == ']' &&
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
    scope->groups.push_back({base, indexed, clock, {}});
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

  std::string value(const std::vector<std::vector<bool>>& samples,
                    size_t step) const {
    std::string text = std::to_string(rows.size()) + "'b";
    for (const auto& row : rows) {
      text += row.has_value() && samples[*row][step] ? '1' : '0';
    }
    return text;
  }
};

// Lists the registers of a scope as pieces. `array` names the array of the
// source when the scope is a memory: its words are the words of that array.
void listRegisters(const Scope& scope,
                   const std::string& path,
                   const std::string& array,
                   const WaveformRequest& request,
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
    const auto& range = request.signals[bits.front().second].range;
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
                  request, pieces, unnamed);
  }
}

// The testbench of a replayed trace, from the values sampled in each step.
std::string writeTestbench(const WaveformRequest& request,
                           const std::vector<std::vector<bool>>& samples,
                           size_t steps) {
  if (!isSourceName(request.top) ||
      request.top.find_first_of(".[") != std::string::npos) {
    return {};
  }
  Scope inputs;
  Scope registers;
  for (size_t i = 0; i < request.signals.size(); ++i) {
    const auto& signal = request.signals[i];
    if (signal.name.empty()) {
      continue;
    }
    if (signal.role == WaveformSignal::Role::Input) {
      addSignal(inputs, signal.name, signal.clock, i);
    } else if (signal.role == WaveformSignal::Role::Register) {
      addSignal(registers, signal.name, false, i);
    }
  }

  std::ostringstream out;
  out << "// Written by kepler-formal.\n";
  for (const auto& line : request.comment) {
    out << "// " << line << "\n";
  }
  out << "//\n"
         "// Replays the trace on the source design: drives the inputs step by "
         "step,\n"
         "// starts the registers at their first values and records every "
         "signal in\n"
         "// replay.vcd. It then tells whether the registers end as in the "
         "trace.\n"
         "`timescale 1ns/1ns\nmodule kepler_formal_replay;\n";
  // The input ports, as the top design declares them.
  std::vector<Piece> ports;
  std::string connections;
  for (const auto& group : inputs.groups) {
    if (!isSourceName(group.name) ||
        group.name.find('[') != std::string::npos) {
      continue;
    }
    connections += std::string(connections.empty() ? "" : ", ") + "." +
                   group.name + "(" + group.name + ")";
    if (group.clock) {
      out << "  logic " << group.name << " = 1'b0;\n  always #" << kHalfPeriod
          << " " << group.name << " = ~" << group.name << ";\n";
      continue;
    }
    Piece port{group.name, false, {}};
    if (!group.indexed) {
      out << "  logic " << group.name << ";\n";
      port.rows.emplace_back(group.bits.front().second);
    } else {
      const auto [low, high] = std::minmax_element(
          group.bits.begin(), group.bits.end());
      const auto range =
          request.signals[group.bits.front().second].range.value_or(
              std::make_pair(static_cast<int>(high->first),
                             static_cast<int>(low->first)));
      out << "  logic [" << range.first << ":" << range.second << "] "
          << group.name << ";\n";
      for (int bit = range.first;; bit += range.first < range.second ? 1 : -1) {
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
    ports.push_back(std::move(port));
  }
  std::vector<Piece> state;
  size_t unnamed = 0;
  listRegisters(registers, "dut", {}, request, state, unnamed);

  out << "  " << request.top << " dut(" << connections << ");\n"
      << "  int differences = 0;\n"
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
  for (size_t step = 0; step < steps; ++step) {
    out << "    // Step " << step << ".\n";
    waitUntil(2 * kHalfPeriod * step);
    for (const auto& port : ports) {
      if (const auto value = port.value(samples, step);
          step == 0 || value != port.value(samples, step - 1)) {
        out << "    " << port.target << " = " << value << ";\n";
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
        out << "    " << (piece.stream ? "{>>{" + piece.target + "}}"
                                       : piece.target)
            << " = " << piece.value(samples, 0) << ";\n";
      }
    }
  }
  out << "    // The last step, before the rising edge that samples it.\n";
  waitUntil(waveformSampleTime(steps - 1) - 1);
  for (const auto& piece : state) {
    const std::string value = piece.value(samples, steps - 1);
    if (piece.stream) {
      out << "    begin logic [" << piece.rows.size() - 1
          << ":0] seen; seen = {>>{" << piece.target << "}}; if (seen !== "
          << value << ") differs(\"" << piece.target << "\"); end\n";
    } else {
      out << "    if (" << piece.target << " !== " << value << ") differs(\""
          << piece.target << "\");\n";
    }
  }
  out << "    if (differences == 0) $display(\"kepler-formal replay: the "
         "simulation follows the trace.\");\n"
         "    else $display(\"kepler-formal replay: the simulation does not "
         "follow the trace.\");\n";
  waitUntil(2 * kHalfPeriod * steps);
  out << "    $finish;\n  end\nendmodule\n";
  return out.str();
}

}  // namespace

size_t waveformSampleTime(size_t step) {
  return kHalfPeriod * (2 * step + 1);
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
  std::unordered_map<size_t, bool> values;
  for (const auto& key : model.stateBits) {
    const size_t variable = model.inputVarByKey.at(key);
    state.push_back({variable, model.nextStateExprByStateKey.at(key)});
    const auto initial = model.initialStateValueByKey.find(key);
    values[variable] =
        initial != model.initialStateValueByKey.end() && initial->second;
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
  std::vector<std::vector<bool>> samples(request.signals.size(),
                                         std::vector<bool>(steps, false));
  bool bad = false;
  for (size_t step = 0; step < steps; ++step) {
    // An input the trace does not name is free: 0.
    for (const auto& [name, variable] : inputByName) {
      values[variable] = false;
    }
    if (frames[step] != nullptr) {
      for (const auto& assignment : frames[step]->assignments) {
        if (const auto input = inputByName.find(assignment.signal);
            input != inputByName.end()) {
          values[input->second] = assignment.value;
        }
      }
    }
    StepValues now(values);
    for (size_t i = 0; i < request.signals.size(); ++i) {
      if (!request.signals[i].clock) {
        samples[i][step] = now.of(request.signals[i].value);
      }
    }
    bad = now.of(request.bad);
    std::vector<bool> next;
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
  if (testbench != nullptr) {
    *testbench = writeTestbench(request, samples, steps);
  }

  Scope root;
  bool anyClock = false;
  for (size_t i = 0; i < request.signals.size(); ++i) {
    if (request.signals[i].name.empty()) {
      continue;
    }
    addSignal(root, request.signals[i].name, request.signals[i].clock, i);
    anyClock = anyClock || request.signals[i].clock;
  }
  std::ostringstream out;
  out << "$version kepler-formal $end\n$comment\n";
  for (const auto& line : request.comment) {
    out << "  " << line << "\n";
  }
  out << "  One clock period is one step. A rising clock edge samples the "
         "values shown before it.\n"
      << "  The rising edge at " << waveformSampleTime(witness.badFrame)
      << " ns samples the last step.\n"
      << "$end\n$timescale 1ns $end\n$scope module " << token(request.top)
      << " $end\n";
  std::vector<Variable> variables;
  declare(root, out, variables);
  out << "$upscope $end\n$enddefinitions $end\n";

  const auto bitsOf = [&](const Variable& variable, size_t step) {
    std::string bits;
    for (const size_t row : variable.rows) {
      bits += samples[row][step] ? '1' : '0';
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
  const auto writeClocks = [&](char level) {
    for (const auto& variable : variables) {
      if (variable.rows.empty()) {
        out << level << variable.code << "\n";
      }
    }
  };
  out << "#0\n$dumpvars\n";
  writeClocks('0');
  for (const auto& variable : variables) {
    if (!variable.rows.empty()) {
      write(variable, bitsOf(variable, 0));
    }
  }
  out << "$end\n";
  for (size_t step = 0; step < steps; ++step) {
    // The rising edge that samples this step: the registers and the inputs
    // take the values of the next step there.
    out << "#" << waveformSampleTime(step) << "\n";
    writeClocks('1');
    for (const auto& variable : variables) {
      if (step + 1 == steps || variable.rows.empty()) {
        continue;
      }
      if (const auto bits = bitsOf(variable, step + 1);
          bits != bitsOf(variable, step)) {
        write(variable, bits);
      }
    }
    if (anyClock || step + 1 == steps) {
      out << "#" << waveformSampleTime(step) + kHalfPeriod << "\n";
      writeClocks('0');
    }
  }
  return out.str();
}

}  // namespace KEPLER_FORMAL::SEC
